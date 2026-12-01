"""Bounded six-head page gates with a local or unsealed-tail mass seed."""

from dataclasses import dataclass
from itertools import combinations
from math import ceil

import numpy as np

from kv_cert_intervals import down, norm_bounds, positive_sum_bounds, scores, sqrt_upper, sum_bounds, up
from kv_region_tree import round_bf16
from probe_kv_page_value_streaming import scale_bounds
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_page_lookahead import (
    BUDGET,
    BUFFER,
    HEADS,
    HEADER_BYTES,
    NORM_BYTES,
    PAGE,
    RAW_ROW_BYTES,
    SHORT_BYTES,
    STATE,
    TILE,
    WIDTH,
    WORK,
    Reads,
    accumulate_page,
    choose_pages,
    cold_block_extra,
    dense_fallback,
    finish,
    line_bytes,
    scale_signed,
    stage_page,
)
from replay_kv_page_value_residuals import box_radius


MEAN = np.dtype([("words", "<u2", WIDTH), ("radius", "<f8")])
INDEX = np.dtype("<i4")
SUMMARY_STATE = 2 * HEADS * 8


def seal_key_means(keys):
    """One BF16 mean and an outward radius per sealed page, independent of the query."""
    x = keys[: len(keys) // PAGE * PAGE].reshape(-1, PAGE, WIDTH)
    result = np.empty(len(x), dtype=MEAN)
    if len(x):
        center = round_bf16(x.mean(axis=1))
        center = np.where(np.isfinite(center), center, 0.0)
        lo, hi = sum_bounds(x, axis=1)
        lo, hi = down(lo / PAGE), up(hi / PAGE)
        result["words"] = center.astype(np.float32).view(np.uint32) >> 16
        result["radius"] = norm_bounds(box_radius(center, lo, hi))[1]
        if not np.array_equal(expand_bf16(result["words"]), center):
            raise ArithmeticError("a sealed key mean changed in BF16 storage")
    return result


def combine_lower(summary, pivot, lower):
    """Scaled lower mass of two disjoint sets, with a finite common pivot."""
    if summary is None:
        return pivot.copy(), lower.copy()
    old_pivot, old_lower = summary
    new = np.maximum(old_pivot, pivot)
    old = down(old_lower * scale_bounds(old_pivot, new)[0])
    part = down(lower * scale_bounds(pivot, new)[0])
    return new, np.maximum(0.0, down(old + part))


def exact_slice(record, query, start, stop, read_key, reads):
    """Use the archived exact score enclosure for any nonempty raw slice of a page."""
    if not 0 < stop - start <= PAGE:
        raise ValueError("raw key slice must fit in one page")
    stage_page(
        record, query, 0, stop - start - 1, 1.0, True, lambda a, b: read_key(start + a, start + b), None, reads
    )


def prepass(mode, query, n, read_key, read_mean, reads):
    summary = None
    if mode == "jensen":
        # sqrt(1/128) has an exactly representable argument.
        qscale = up(norm_bounds(query)[1] * sqrt_upper(1.0 / WIDTH))
        for page in range(n // PAGE):
            reads.prepass_page_handoffs += int(page > 0)
            mean = read_mean(page)
            reads.synopsis_bytes += MEAN.itemsize
            lo = scores(query, expand_bf16(mean["words"])[None, :])[0][:, 0]
            ell = down(lo - up(qscale * mean["radius"]))
            if not np.isfinite(ell).all():
                raise ArithmeticError("unusable Jensen score pivot")
            # Sum exp(s_i) >= PAGE exp(mean s_i) >= PAGE exp(ell).
            summary = combine_lower(summary, ell, np.full(HEADS, float(PAGE)))
    if mode == "exact":
        reads.key_passes += 1
        record = np.empty((), dtype=BUFFER)
        for start in range(0, n + 1, PAGE):
            reads.prepass_page_handoffs += int(start > 0)
            exact_slice(record, query, start, min(n + 1, start + PAGE), read_key, reads)
            summary = combine_lower(summary, record["pivot"], record["mass_lo"])
    return summary


@dataclass
class GateReads(Reads):
    synopsis_bytes: int = 0
    state_handoffs: int = 0
    retained_page_handoffs: int = 0
    prepass_page_handoffs: int = 0
    peak_page_slots: int = 0
    flush_subsets_checked: int = 0
    fixed_to_final: list | None = None
    seed_to_final: list | None = None


class Running:
    def __init__(self, n, cap, read_value, reads):
        self.n, self.cap, self.read_value, self.reads = n, cap, read_value, reads
        self.state = np.zeros((), dtype=STATE)
        self.work = np.empty((), dtype=WORK)
        self.seed = self.fixed = None

    def add_masses(self, records):
        st = self.state
        pivot = np.max(records["pivot"], axis=0)
        if self.reads.commits:
            pivot = np.maximum(st["pivot"], pivot)
            lo, hi = scale_bounds(st["pivot"], pivot)
            st["mass_lo"] = np.maximum(0.0, down(st["mass_lo"] * lo))
            st["mass_hi"] = up(st["mass_hi"] * hi)
            st["error"] = up(st["error"] * hi)
            scale_signed(st["num_lo"], st["num_hi"], lo, hi, self.work)
        st["pivot"] = pivot
        for p in records:
            lo, hi = scale_bounds(p["pivot"], pivot)
            st["mass_lo"] = np.maximum(0.0, down(st["mass_lo"] + down(p["mass_lo"] * lo)))
            st["mass_hi"] = up(st["mass_hi"] + up(p["mass_hi"] * hi))
        if not np.all((st["mass_lo"] > 0.0) & np.isfinite(st["mass_hi"])):
            raise ArithmeticError("ordinary running mass lost its positive lower endpoint")

    def denominator(self):
        if self.fixed is None:
            return self.state["mass_lo"]
        pivot, mass = self.fixed
        floor = np.maximum(0.0, down(mass * scale_bounds(pivot, self.state["pivot"])[0]))
        if not np.isfinite(floor).all():
            raise ArithmeticError("fixed mass floor overflow")
        # Both terms lower-bound total mass. Their underlying rows may overlap.
        return np.maximum(self.state["mass_lo"], floor)

    def charges(self, records):
        factor = scale_bounds(records["pivot"], self.state["pivot"])[1]
        return up(records["charge"] * factor)

    def value(self, page, start, stop, coded):
        page["mass_lo"], page["mass_hi"] = scale_bounds(page["pivot"], self.state["pivot"])
        accumulate_page(self.state, page, start, stop, coded, self.read_value, self.reads, self.n, self.work)

    def release(self, p, index, coded):
        self.value(p, index * PAGE, (index + 1) * PAGE, coded)
        if not coded:
            self.reads.raw_pages += 1
            self.reads.audited_raw_bits |= 1 << index

    def admit(self, charge, mass):
        candidate = up(self.state["error"] + charge)
        if np.all(up(candidate / mass) <= BUDGET):
            self.state["error"] = candidate
            return True
        return False

    def boundary(self, pending=0):
        if self.reads.commits:
            self.reads.state_handoffs += 1
            self.reads.retained_page_handoffs += pending
        self.reads.commits += 1

    def verify_gate(self):
        bound = float(up(self.state["error"] / self.denominator()).max())
        if not 0.0 <= bound <= BUDGET:
            raise ArithmeticError("streaming commit exceeded the six-head allowance")
        self.reads.max_prefix = max(self.reads.max_prefix, bound)

    def result(self):
        # The numerical result and measured residual use the exact-key full mass interval.
        for label, summary in (("seed_to_final", self.seed), ("fixed_to_final", self.fixed)):
            if summary is not None:
                pivot, mass = summary
                low = np.maximum(0.0, down(mass * scale_bounds(pivot, self.state["pivot"])[0]))
                ratio = np.maximum(0.0, down(low / self.state["mass_hi"]))
                if np.any(ratio > 1.0):
                    raise ArithmeticError("lower mass exceeds the final upper mass")
                setattr(self.reads, label, ratio.tolist())
        return finish(self.state, self.cap, self.reads)


def flush_choice(prior, charges, mass):
    """Try increasing raw cardinalities on at most fifteen already-resident pages."""
    n = len(charges)
    # Try high-impact raw pages first within each cardinality.
    order = np.argsort(-(charges / mass).max(axis=1), kind="stable")
    tried = 0
    for count in range(n + 1):
        for raw in combinations(order, count):
            tried += 1
            coded = np.ones(n, dtype=bool)
            if raw:
                coded[list(raw)] = False
            error = up(prior + positive_sum_bounds(charges[coded].T)[1]) if coded.any() else prior.copy()
            if np.all(up(error / mass) <= BUDGET):
                return coded, error, tried
    raise ArithmeticError("the committed residual exhausted its budget at the final flush")


def streaming(query, n, cap, slots, mode, retained, read_key, read_header, read_value, read_mean, reads):
    if not 0.0 < cap < np.inf:
        raise ArithmeticError("the ordinary stream requires a positive finite norm endpoint")
    if slots not in (1, 2, 4, 8, 16) or (not retained and slots > 4):
        raise ValueError("unsupported number of page slots")
    if mode not in ("current", "tail", "jensen", "exact", "pressure") or (mode == "pressure" and not retained):
        raise ValueError("unknown denominator")
    sealed, tail = divmod(n, PAGE)
    fixed = prepass(mode, query, n, read_key, read_mean, reads)
    buf = np.empty(slots, dtype=BUFFER)
    gate = Running(n, cap, read_value, reads)
    start = n if mode == "current" else sealed * PAGE
    exact_slice(buf[0], query, start, n + 1, read_key, reads)
    gate.add_masses(buf[:1])
    gate.seed = (buf[0]["pivot"].copy(), buf[0]["mass_lo"].copy())
    gate.fixed = combine_lower(fixed, *gate.seed) if mode == "jensen" else fixed
    gate.value(buf[0], start, n + 1, False)
    gate.boundary()
    reads.peak_page_slots = 1
    if retained:
        # A page record stays in its own pivot until its value is opened.
        ids = np.full(slots, -1, dtype=INDEX)
        for page in range(sealed):
            prior = int(np.count_nonzero(ids >= 0))
            slot = int(np.flatnonzero(ids < 0)[0])
            stage_page(buf[slot], query, page, n, cap, False, read_key, read_header, reads)
            ids[slot] = page
            gate.add_masses(buf[slot : slot + 1])
            occupied = np.flatnonzero(ids >= 0)
            reads.peak_page_slots = max(reads.peak_page_slots, len(occupied))
            if len(occupied) == slots:
                mass = gate.denominator()
                # Select only small metadata fields. Fancy indexing the entire
                # structured record would copy a second window of score endpoints.
                factors = scale_bounds(buf["pivot"][occupied], gate.state["pivot"])[1]
                charge = up(buf["charge"][occupied] * factors)
                fraction = charge / mass
                if mode == "pressure":
                    left = np.maximum(1.0 / 32.0, 1.0 - gate.state["error"] / mass / BUDGET)
                    fraction = fraction / left
                priority = fraction.max(axis=1)
                chosen = int(np.lexsort((ids[occupied], priority))[0])
                evict = int(occupied[chosen])
                gate.release(buf[evict], int(ids[evict]), gate.admit(charge[chosen], mass))
                ids[evict] = -1
            gate.verify_gate()
            gate.boundary(prior)
        occupied = np.flatnonzero(ids >= 0)
        if len(occupied):
            # The tail is already consumed for all retained policies in this study.
            mass = gate.denominator()
            charge = up(buf["charge"][occupied] * scale_bounds(buf["pivot"][occupied], gate.state["pivot"])[1])
            if mode == "pressure":
                coded, gate.state["error"], reads.flush_subsets_checked = flush_choice(
                    gate.state["error"], charge, mass
                )
                for i, slot in enumerate(occupied):
                    gate.release(buf[slot], int(ids[slot]), coded[i])
            else:
                rank = np.lexsort((ids[occupied], (charge / mass).max(axis=1)))
                for i in rank:
                    slot = int(occupied[i])
                    gate.release(buf[slot], int(ids[slot]), gate.admit(charge[i], mass))
            gate.verify_gate()
    else:
        for first in range(0, sealed, slots):
            count = min(slots, sealed - first)
            for offset in range(count):
                stage_page(buf[offset], query, first + offset, n, cap, False, read_key, read_header, reads)
            active = buf[:count]
            gate.add_masses(active)
            coded, gate.state["error"] = choose_pages(
                gate.state["error"], gate.charges(active), gate.denominator()
            )
            for offset, p in enumerate(active):
                gate.release(p, first + offset, bool(coded & (1 << offset)))
            reads.peak_page_slots = max(reads.peak_page_slots, count)
            gate.verify_gate()
            gate.boundary()
    if mode == "current" and tail:
        # The local pair was already consumed. Only the historical unsealed rows remain.
        exact_slice(buf[0], query, sealed * PAGE, n, read_key, reads)
        gate.add_masses(buf[:1])
        gate.value(buf[0], sealed * PAGE, n, False)
        gate.boundary()
    return gate.result()


def execute(query, n, cap, slots, mode, retained, read_key, read_header, read_value, read_mean):
    reads = GateReads()
    if cap[1] == 0.0:
        if cap[0] != 0.0:
            raise ValueError("inconsistent zero norm pair")
        reads.key_passes = 0
        return (np.zeros((HEADS, WIDTH)), *(np.zeros(HEADS) for _ in range(3))), reads, False
    try:
        out = streaming(
            query, n, cap[0], slots, mode, retained, read_key, read_header, read_value, read_mean, reads
        )
        return out, reads, False
    except ArithmeticError:
        # Historical keys from an incomplete primary scan are conservatively billed in full.
        out = dense_fallback(query, n, cap[0], read_key, read_value, reads)
        return out, reads, True


def charge(n, slots, mode, retained, reads, retry, key_bytes, key_aligned):
    key, padded = key_bytes * reads.key_passes, key_aligned * reads.key_passes
    bill = key + reads.headers + reads.synopsis_bytes + reads.raw + reads.short + NORM_BYTES
    aligned = padded + sum(
        line_bytes(x, 128) for x in (reads.headers, reads.synopsis_bytes, reads.raw, reads.short, NORM_BYTES)
    )
    if (
        reads.key_passes
        and not retry
        and (
            reads.headers != n // PAGE * HEADER_BYTES
            or reads.raw != (reads.raw_pages * PAGE + n % PAGE) * RAW_ROW_BYTES
            or reads.short != (n // PAGE - reads.raw_pages) * PAGE * SHORT_BYTES
            or reads.synopsis_bytes != (n // PAGE * MEAN.itemsize if mode == "jensen" else 0)
        )
    ):
        raise ArithmeticError("page counters disagree with physical reads")
    # The header stream is chronological. Each charged value page starts on a line.
    # A failed value tile may leave an incomplete coded page, rounded up here.
    cold_headers, cold_short = cold_block_extra(
        reads.headers, ceil(reads.short / (PAGE * SHORT_BYTES)) * PAGE * SHORT_BYTES, 1 if retained else slots
    )
    synopsis_cold = sum(
        line_bytes((i * MEAN.itemsize) % 128 + MEAN.itemsize, 128)
        for i in range(reads.synopsis_bytes // MEAN.itemsize)
    ) - line_bytes(reads.synopsis_bytes, 128)
    fixed_bytes = SUMMARY_STATE if mode in ("exact", "jensen") else 0
    handoffs = reads.state_handoffs + int(retry and reads.commits > 0)
    state_spill = 2 * (STATE.itemsize + fixed_bytes) * handoffs + 2 * SUMMARY_STATE * reads.prepass_page_handoffs
    held_spill = 2 * (BUFFER.itemsize + INDEX.itemsize) * reads.retained_page_handoffs
    if retry:
        if retained and reads.commits:
            held_spill += 2 * (slots - 1) * (BUFFER.itemsize + INDEX.itemsize)
        state_spill += 2 * max(0, ceil((n + 1) / PAGE) - 1) * (HEADS * 68 + STATE.itemsize)
    endpoint_spill = 2 * 2 * HEADS * 8 * n * (int(reads.key_passes > 0) + int(retry))
    return {
        "raw_pages": reads.raw_pages,
        "raw_mask_hex": reads.audited_raw_bits.to_bytes((n // PAGE + 7) // 8, "little").hex(),
        "key_passes": reads.key_passes,
        "key_bytes": key,
        "norm_bytes": NORM_BYTES,
        "value_header_bytes": reads.headers,
        "key_synopsis_bytes": reads.synopsis_bytes,
        "raw_bytes": reads.raw,
        "coded_bytes": reads.short,
        "backing_bytes": bill,
        "aligned_bytes": aligned,
        "cold_aligned_bytes": aligned + cold_headers + cold_short + synopsis_cold,
        "state_spill_bytes": state_spill,
        "held_record_spill_bytes": held_spill,
        "endpoint_spill_bytes": endpoint_spill,
        "peak_page_slots": reads.peak_page_slots,
        "fixed_mass_bytes": fixed_bytes,
        "sealed_value_tile_rows": TILE,
        "peak_decoded_value_bytes": reads.peak_decoded,
        "peak_input_value_bytes": reads.peak_value_input,
        "max_commit_upper": reads.max_prefix,
        "fallback": retry,
    }


def self_check():
    """Check information order, retry bills, sealed means and the smallest histories."""
    from kv_cert_reference import dense_reference_bounds, reference_error_bounds

    competing = np.zeros((3, HEADS))
    competing[:, :2] = [[0.044, 0.0], [0.023, 0.022], [0.02, 0.02]]
    chosen, _, tried = flush_choice(np.zeros(HEADS), competing, np.ones(HEADS))
    assert chosen.tolist() == [False, True, True] and 1 < tried <= 8
    n = 5 * PAGE + 3
    query = np.zeros((HEADS, WIDTH))
    keys = np.zeros((n + 1, WIDTH))
    values = np.zeros_like(keys)
    values[:, 0] = np.resize([1.0, -0.5, 0.25], n + 1)
    values[:, 1] = np.resize([0.125, 0.0, -0.25, 0.5], n + 1)
    lo = float(norm_bounds(values)[0].max())
    hi = float(norm_bounds(values)[1].max())
    summary = seal_key_means(keys)
    assert summary.dtype.itemsize == 264 and np.array_equal(seal_key_means(keys[: 3 * PAGE + 48]), summary[:3])
    mean = np.zeros(WIDTH, dtype=np.uint16)
    header = (mean, 0.0, 0.0)
    ref = dense_reference_bounds(query, keys, values)
    for mode in ("current", "tail", "jensen", "exact"):
        for retained in (False, True):
            seen, visits = [], []

            def read_k(a, b):
                seen.append(("key", a, b))
                return keys[a:b]

            def read_h(j):
                seen.append(("header", j, j + 1))
                return header

            def read_v(coded, a, b):
                visits.extend(range(a, b))
                seen.append(("value", a, b))
                return values[a:b], (b - a) * (SHORT_BYTES if coded else RAW_ROW_BYTES)

            def read_mean(j):
                seen.append(("summary", j, j + 1))
                return summary[j]

            result, reads, retry = execute(
                query, n, (lo, hi), 4, mode, retained, read_k, read_h, read_v, read_mean
            )
            assert not retry and np.all(reference_error_bounds(result[0], ref)[1] <= result[1])
            assert sorted(visits) == list(range(n + 1)) and reads.raw_pages == 0
            keys_seen = [j for kind, a, b in seen if kind == "key" for j in range(a, b)]
            start = n if mode == "current" else n // PAGE * PAGE
            if mode == "exact":
                assert keys_seen[: n + 1] == list(range(n + 1))
                keys_seen = keys_seen[n + 1 :]
            assert keys_seen[: n + 1 - start] == list(range(start, n + 1)) and sorted(keys_seen) == list(
                range(n + 1)
            )
            assert [a for kind, a, _ in seen if kind == "header"] == list(range(n // PAGE))
            if mode == "jensen":
                assert seen[: n // PAGE] == [("summary", j, j + 1) for j in range(n // PAGE)]
            bill = charge(n, 4, mode, retained, reads, False, 10000, 10240)
            assert bill["key_passes"] == 1 + int(mode == "exact")
            assert bill["key_synopsis_bytes"] == (n // PAGE) * MEAN.itemsize * int(mode == "jensen")
            assert bill["raw_bytes"] == n % PAGE * RAW_ROW_BYTES
    # A finite, high common logit erases the ordinary shifted lower endpoint.
    # The exact-integer retry keeps the pre-read synopsis and charges all keys.
    query[:, 0] = 2.0**60
    keys[:, 0] = 2.0**60
    keys[::2, 1], query[:, 1] = 2.0**4, 1.0
    summary = seal_key_means(keys)
    result, reads, retry = execute(query, n, (lo, hi), 4, "jensen", False, read_k, read_h, read_v, read_mean)
    assert retry and np.all(
        reference_error_bounds(result[0], dense_reference_bounds(query, keys, values))[1] <= result[1]
    )
    bill = charge(n, 4, "jensen", False, reads, True, 10000, 10240)
    assert bill["key_passes"] == 3 and bill["key_synopsis_bytes"] == (n // PAGE) * MEAN.itemsize
    assert bill["raw_bytes"] == n * RAW_ROW_BYTES
    # A primary failure after two coded pages keeps their payload and header charges.
    keys[: 2 * PAGE], keys[n // PAGE * PAGE :] = 0.0, 0.0
    result, reads, retry = execute(query, n, (lo, hi), 1, "tail", False, read_k, read_h, read_v, read_mean)
    bill = charge(n, 1, "tail", False, reads, retry, 10000, 10240)
    assert retry and bill["key_passes"] == 3 and bill["coded_bytes"] == 2 * PAGE * SHORT_BYTES
    assert bill["raw_bytes"] == (n + n % PAGE) * RAW_ROW_BYTES and bill["value_header_bytes"] == 2 * HEADER_BYTES
    assert np.all(reference_error_bounds(result[0], dense_reference_bounds(query, keys, values))[1] <= result[1])

    def forbidden(*_):
        raise AssertionError("a zero norm should consume only the norm pair")

    result, reads, retry = execute(
        query, n, (0.0, 0.0), 4, "jensen", True, forbidden, forbidden, forbidden, forbidden
    )
    assert (
        not retry
        and np.all(result[1] == 0.0)
        and charge(n, 4, "jensen", True, reads, False, 10000, 10240)["backing_bytes"] == NORM_BYTES
    )
    for tiny_n in (0, 3, PAGE, 2 * PAGE - 1):
        keys[:] = 0.0
        tiny_cap = tuple(float(x.max()) for x in norm_bounds(values[: tiny_n + 1]))
        result, reads, retry = execute(
            query, tiny_n, tiny_cap, 4, "current", False, read_k, read_h, read_v, read_mean
        )
        assert not retry and reads.raw == (tiny_n % PAGE) * RAW_ROW_BYTES
        assert np.all(
            reference_error_bounds(
                result[0], dense_reference_bounds(query, keys[: tiny_n + 1], values[: tiny_n + 1])
            )[1]
            <= result[1]
        )
    print("Tail-page gate fixtures passed")


if __name__ == "__main__":
    self_check()
