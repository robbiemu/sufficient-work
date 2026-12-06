"""Evaluate the frozen stacked split using directed residual square roots."""

from dataclasses import dataclass

import numpy as np

import stacked

R = stacked.R
EXTRA_FIELDS = 18 * 8 + 2 * 8
COMPACT_EXTRA = (stacked.align(4088 + EXTRA_FIELDS) - stacked.align(4088)) * 2


@dataclass
class Residual:
    parts: tuple
    regular: int
    caps: tuple
    gamma: tuple

    def endpoints(self, selection):
        a, _, key_local, key_x, value_local, value_x = self.parts
        local = a[:, selection]
        ids = np.arange(selection.start or 0, selection.stop or a.shape[1])
        squares = []
        for close, x, gamma in zip((key_local, value_local), (key_x, value_x), self.gamma):
            x, close = x[:, selection], close[:, selection]
            gamma = gamma[:, None]
            # A tie uses the local option. The same rounded comparison and
            # represented endpoints are used at initialization and removal.
            threshold = np.maximum(gamma, 2.**-460)
            stack = ((ids < self.regular) & (gamma > 0.) &
                     (stacked.hub_cost(x, threshold) < close))
            retained = np.where(stack, np.minimum(x, threshold), 0.)
            excess = np.where(stack, np.maximum(0., R.up(x - retained)), close)
            local = R.add(local, excess)
            squares.append(np.where(stack, R.mul(retained, retained), 0.))
        return np.stack((local, *squares))

    def initial(self):
        return R.usum(self.endpoints(slice(None)))

    def remove(self, upper, page):
        terms = self.endpoints(slice(page, page + 1))[:, :, 0]
        return np.maximum(0., R.up(upper - terms))

    def total(self, residual):
        local, key_square, value_square = residual
        for cap, square in zip(self.caps, (key_square, value_square)):
            product = np.where(square > 0., R.mul(cap, square), 0.)
            local = R.add(local, stacked.sqrt_upper(product))
        return local

    def legacy_lower(self, opened):
        """An optimistic Young total, used only to diagnose a rejection."""
        a, _, key_local, key_x, value_local, value_x = self.parts
        closed = np.setdiff1d(np.arange(a.shape[1]), opened)
        correction = a[:, closed].copy()
        offset = np.zeros(6)

        def lower(value):
            return np.maximum(0., R.down(value))

        for close, x, cap, gamma in zip((key_local, value_local), (key_x, value_x), self.caps, self.gamma):
            t = np.maximum(gamma[:, None], 2.**-460)
            x = x[:, closed]
            retained = np.minimum(x, t)
            excess = lower(x - retained)
            young = lower(excess + lower(lower(retained * retained) / R.up(2 * t)))
            close = close[:, closed]
            enabled = (gamma[:, None] > 0.) & (closed < self.regular)
            correction = lower(correction + np.where(enabled, np.minimum(close, young), close))
            offset = lower(offset + lower(cap * (gamma / 2)))
        return lower(R.positive_sum_bounds(correction)[0] + offset)

    def alternate(self, data):
        base, check, opened, *others = data

        def issue(state):
            tighter = np.minimum(state[2], self.total(state[6]))
            return check((*state[:2], tighter, *state[3:6]))

        def prefixes(state, order):
            residual = state[6]
            for page in order:
                current = next(opened(state[:6], (page,)))
                residual = self.remove(residual, page)
                state = (*current, residual)
                yield state

        return ((*base, self.initial()), issue, prefixes, *others)


def setup(q, keys, values, suffix_k, suffix_v, header, files):
    reweight = stacked.reweight
    capture = []

    def remember(current, part, scale, z, n):
        a, b, offset, gamma = reweight(current, part, scale, z, n)
        capture.append(Residual(part, current[6], (current[8], current[7]), gamma))
        return a, b, offset, gamma

    stacked.reweight = remember
    try:
        data = stacked.setup(q, keys, values, suffix_k, suffix_v, header, files)
    finally:
        stacked.reweight = reweight
    return data, capture[0]


def same_order(data, alternate, record, ref=None):
    """Hold the originally executed page sequence fixed up to earlier issue."""
    current = alternate.alternate(data)
    state, check, opened = current[:3]
    output, _, pressure, passed = check(state)
    index = 0
    if not passed:
        for index, state in enumerate(opened(state, record["pages"]), 1):
            output, _, pressure, passed = check(state)
            if passed:
                break
    if not passed:
        if set(record["pages"]) != set(range(alternate.parts[0].shape[1])):
            raise ArithmeticError("cannot retire unopened pages")
        state = (*state[:2], np.zeros(6), np.zeros(6), *state[4:])
        output, _, pressure, passed = check(state)
    if not passed:
        raise ArithmeticError("tighter alternative failed the original issued order")

    _, _, old_pressure, old_pass = data[1](state[:6])
    saved = len(record["pages"]) - index
    if saved and old_pass:
        raise AssertionError("original guard passed at a skipped prefix")
    if saved < 0:
        raise AssertionError("candidate replay opened more pages than its fixed order")
    result = {"pages": index, "saved_pages": saved, "pressure": float(pressure.max()),
            "baseline_pressure_at_issue": float(old_pressure.max()), "baseline_passed": old_pass,
            "extra_persistent_bytes": EXTRA_FIELDS,
            "extra_two_way_compact_bytes": COMPACT_EXTRA if index else 0,
              "extra_coefficient_rescan_bytes": stacked.align(120 * alternate.parts[0].shape[1])}
    if saved:
        optimistic = alternate.legacy_lower(record["pages"][:index])
        _, _, optimistic_pressure, optimistic_passed = data[1]((*state[:2], optimistic, *state[3:6]))
        result["optimistic_young_pressure"] = float(optimistic_pressure.max())
        result["optimistic_young_passed"] = optimistic_passed
    if ref is not None:
        upper = float(stacked.reference_error_bounds(output, ref)[1].max())
        if upper > result["pressure"]:
            raise RuntimeError("independent reference exceeded the tighter guard")
        result["reference_error"] = upper
    return result
