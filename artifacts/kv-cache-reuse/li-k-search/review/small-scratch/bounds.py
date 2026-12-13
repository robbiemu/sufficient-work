"""Independent dense-active-set evaluation of the compact block majorants."""
from math import isqrt

import numpy as np


F = 8192
T = 2**53
SCALE = 2**64
PRICES = (2, 8, 32, 128)


def up(n, d):
    q, r = divmod(n, d)
    return q + bool(r)


def root_up(n, d=1):
    k = isqrt(n // d)
    return k + (k*k*d < n)


def peak(a, g, c, n, d):
    """Max of both endpoints and any admissible interior stationary point, rounded up."""
    endpoint = max(0, up(d*g-n*c*c, d))
    twice_bend = 2*(n*c*c - d*(g-a))
    if 0 < d*a < twice_bend:
        # The quadratic at y=Da/(2V) is a*y/2.
        return max(endpoint, up(d*a*a, 2*twice_bend))
    return endpoint


def scale_linear(base, gain, width, e):
    if not width or not gain:
        return 0
    n, d = (base*width)**2, 128
    if e < 0:
        d <<= -2*e
    else:
        n <<= 2*e
    return min(gain, root_up(n, d))


class Block:
    """All row terms come from published geometry. Updates rescan the entire active set."""

    def __init__(self, block, q, maximum, support, caps, seen, paid, norms, exp, oracle):
        weights = block.span.astype(object) * q.astype(object)
        geometry = 256*(2*block.code.astype(object)+1) + block.mean[16]
        self.proxy = F*int(block.lo.astype(object) @ q.astype(object)) + geometry @ weights
        self.energy = int(block.radius[16])**2 * sum(int(v)**2 for v in weights)
        self.Q0 = self.residual_budget(seen, paid)
        self.digit_refs = 0
        self.baseline_calls = 0
        self.rows = []
        widths, gains, baselines, linear, slopes = [], [], [], [], []
        for row, (p, z, raw_cap) in enumerate(zip(self.proxy, support, caps, strict=True)):
            limit = F*min(int(z), int(maximum))
            p, cap = int(p), int(raw_cap)
            width = max(0, limit-p)
            if seen[row]:
                # The executable never stores terms or evaluates the exponential for an opening purchase.
                width, base = 0, cap
            elif width:
                deficit = F*int(maximum)-p
                assert 0 < deficit < 2**64
                self.baseline_calls += 1
                self.digit_refs += sum(v != 0 for v in deficit.to_bytes(8, 'little'))
                base = min(cap, T, oracle.floor(deficit)+1)
            else:
                base = cap
            gain = cap-base
            widths.append(width)
            gains.append(gain)
            baselines.append(base)
            linear.append(scale_linear(base, gain, width, exp))
            slopes.append(up(gain*SCALE, width) if width else 0)
        self.weights = []
        for factor in (np.ones(len(caps), dtype='i8'), norms):
            b = [int(v) for v in factor]
            W = sum(b[i]*gains[i] for i in np.flatnonzero(~seen))
            self.weights.append(W)
            fields = []
            for i, v in enumerate(b):
                cap, base, slope = int(caps[i]), baselines[i], slopes[i]
                col = [v*cap, v*base, v, (v*slope)**2]
                for divisor in PRICES:
                    col.append(peak(v*linear[i], v*gains[i], widths[i], W, self.Q0*divisor)
                               if self.Q0 and W else 0)
                fields.append(col)
            self.rows.append(np.asarray(fields, dtype=object))

    def residual_budget(self, seen, paid):
        known = F*paid[seen].astype(object) - self.proxy[seen]
        return self.energy - int(known @ known)

    def evaluate(self, seen, paid):
        q = self.residual_budget(seen, paid)
        assert 0 <= q <= self.Q0
        bounds = []
        for w, table in zip(self.weights, self.rows, strict=True):
            cap, base, slack, squares, *intercepts = map(int, table[~seen].sum(axis=0))
            if not q or not w or cap == base:
                bounds.append((cap, base, base))
                continue
            chord = min(cap, base+slack+root_up(q*squares, SCALE*SCALE))
            dual = min(chord, *(base+slack+i+up(q*w, self.Q0*d)
                                for i, d in zip(intercepts, PRICES, strict=True)))
            bounds.append((cap, chord, dual))
        return np.array(bounds, dtype=object)


def audit_block(group, seen, paid, dense_dots, true_tickets, norms, bounds):
    """Observer-only check against every hidden original ticket after each changed block."""
    residuals = F*dense_dots.astype(object) - group.proxy
    rem = residuals[~seen]
    assert int(rem @ rem) <= group.residual_budget(seen, paid)
    true = true_tickets[~seen].astype(object)
    actual = (int(true.sum()), int(true @ norms[~seen].astype(object)))
    for value, (cap, chord, dual) in zip(actual, bounds, strict=True):
        assert value <= dual <= chord <= cap

