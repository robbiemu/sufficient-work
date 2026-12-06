#!/usr/bin/env python3
"""Matched RefineKV page-selection replay for pinned BF16 groups.

The byte ledger models explicit payloads and packed heap accesses. It is
separate from instrumented Python/NumPy wall time and hardware traffic.
"""
import argparse
from collections import Counter, defaultdict
from copy import copy
from hashlib import sha256
from io import BytesIO
import heapq
import json
from math import ceil, inf, isfinite, ldexp, nextafter, sqrt
import os
from pathlib import Path
import sys
from time import perf_counter_ns
from unittest.mock import patch

import numpy as np

REPO = Path(os.environ.get("REKV_REPO", "/private/tmp/sufficient-work-kv-lean.6bJu7q"))
sys.path.insert(0, str(REPO / "scripts"))
import kv_refinekv_rescore as rekv
from kv_cert_intervals import distance_upper, down, scores, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_refinekv_rescore import MA, MT, RA, RB, CoefficientRangeError, Group, Header, Reader
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_refinekv_rescore import MANIFEST_SHA256
from kv_trace_provenance import verified_layer

CAPTURES = Path("/private/tmp/sufficient-work-rekv-fresh-01a2277a")
METHODS = ("fixed", "two", "eager_head", "deferred_head", "every", "lazy", "vector_envelope")
TARGET = down(.05).item()
RANK_LANES = 18                          # two binary64 coefficients plus u16 exponent
HEAP_ENTRY = 16                          # f64 envelope, u32 ID, 4 B alignment
RECORD = 12                              # packed f64 score plus u32 ID
TINY = np.finfo(np.float64).tiny
SLACK_FACTOR = 1. + 2.**-50               # > (1 + unit roundoff)^2


def emit_bf16(point):
    """Round binary64 directly to BF16, including ties to even and subnormals."""
    _, frexp_exp = np.frexp(np.abs(point))
    quantum = np.ldexp(np.ones_like(point), np.maximum(frexp_exp - 8, -133))
    output = np.rint(point / quantum) * quantum
    if not np.isfinite(output).all() or np.any(np.abs(output) > ldexp(255., 120)):
        raise CoefficientRangeError("BF16 output cannot be represented")
    return output


def bf16_eq4_stop(reader):
    """The common six-head Eq. 4 stop, including the BF16 emission displacement."""
    if not reader.can_stop():
        return None
    candidate, bound, _ = reader.candidate()
    output = emit_bf16(candidate)
    data = reader.data
    displacement = up(distance_upper(output, candidate) / data.vlo)
    bound = up(bound + displacement)
    error = np.linalg.norm(output - data.dense, axis=1) / data.vscale
    if np.any(error > bound + 1e-12):
        raise AssertionError("BF16 dense diagnostic exceeds the issued upper bound")
    if data.reference is not None and np.any(reference_error_bounds(output, data.reference)[1] > bound):
        raise AssertionError("BF16 directed dense audit exceeds the issued upper bound")
    if np.all(bound <= TARGET):
        reader.ledger["output_write_bytes"] = 2 * data.width * data.heads
        return output, bound, error
    return None


def precision_completion(reader, reason):
    group = reader.data
    ref = group.reference or dense_reference_bounds(group.q, group.keys, group.values)
    output = emit_bf16(.5 * ref.lower + .5 * ref.upper)
    _, bound = reference_error_bounds(output, ref)
    if np.any(bound > TARGET):
        raise ArithmeticError("BF16 dense precision completion failed")
    reader.ledger["raw_bf16_bytes"] += len(group.keys) * group.width * 4
    reader.ledger["output_write_bytes"] = 2 * group.width * group.heads
    reader.ledger["global_checks"] += 1
    reader.closed[:] = False
    reader.reads = int(group.header.counts.sum())
    got = reader.report(output, bound, bound)
    got["precision_completion"] = reason
    return got, output


def normalizers(reader):
    z = rekv.rounded(reader.remaining[MA] + reader.open_mass[0])
    total = reader.remaining[MT] + reader.open_mass[0]
    scale = np.array([max(0, int(s).bit_length() - 1075) for s in total])
    t = np.array([int(s) / (rekv.MASS_UNIT << int(e)) for s, e in zip(total, scale)])
    if np.any(t <= 0.) or np.any(z <= 0.) or not np.isfinite(t).all():
        raise CoefficientRangeError("nonpositive or unrepresentable rank denominator")
    return t, z, scale


def score_planes(data, ids, normalization):
    t, z, scale = normalization
    return (np.ldexp(data.coeff[RA][:, ids] / t[:, None],
                     data.exponent[:, ids] - scale[:, None]) +
            data.coeff[RB][:, ids] / z[:, None])


def record_sort(stats, count):
    stats["sort_calls"] += 1
    stats["sort_input_records"] += count
    # Optional policy comparison, independent of the base logical ledger.
    # Reference implementation: materialize complete packed records at every
    # out-of-place binary merge level. NumPy may use a different implementation.
    stats["full_merge_sort_extra_bytes"] += 2 * RECORD * count * max(0, (count - 1).bit_length())


def best_ids(ids, rank_score, take, stats):
    if take is None:
        record_sort(stats, len(ids))
        return ids[np.lexsort((ids, -rank_score))]
    stats["partition_input_records"] += len(ids)
    # Split at the exact threshold, then respect ascending IDs on ties.
    threshold_at = len(ids) - take
    threshold = np.partition(rank_score, threshold_at)[threshold_at]
    better = np.flatnonzero(rank_score > threshold)
    equal = np.flatnonzero(rank_score == threshold)
    # All full scans enumerate live pages in ascending ID order.
    picked = np.r_[better, equal[:take - len(better)]]
    stats["top_k_sort_input_records"] += len(picked)
    return ids[picked[np.lexsort((ids[picked], -rank_score[picked]))]]


def full_rank(reader, ids, normalization, stats, take=None, want_planes=False):
    h = reader.data.heads
    deltas = score_planes(reader.data, ids, normalization)
    reader.ledger["rankings"] += 1
    reader.ledger["coefficient_read_bytes"] += RANK_LANES * h * len(ids)
    reader.ledger["selection_bytes"] += reader.data.npages + RECORD * len(ids)
    stats["full_score_batches"] += 1
    stats["full_score_evaluations"] += h * len(ids)
    maximum = deltas.max(axis=0)
    order = best_ids(ids, maximum, take, stats)
    reader.ledger["selection_bytes"] += 4 * len(order)
    return order, deltas if want_planes else None


class BinaryHeap:
    """Instrument explicit accesses to a packed binary heap of score envelopes."""

    def __init__(self, records, stats):
        self.records, self.stats = records, stats
        stats["heap_entry_writes"] += len(records)
        for slot in range(len(records) // 2 - 1, -1, -1):
            self.sift(slot, self.get(slot))

    def get(self, slot):
        self.stats["heap_entry_reads"] += 1
        return self.records[slot]

    def put(self, slot, record):
        self.stats["heap_entry_writes"] += 1
        self.records[slot] = record

    def sift(self, slot, record):
        size = len(self.records)
        while (child := 2 * slot + 1) < size:
            candidate = self.get(child)
            if child + 1 < size:
                sibling = self.get(child + 1)
                if sibling < candidate:
                    child, candidate = child + 1, sibling
            if record <= candidate:
                break
            self.put(slot, candidate)
            slot = child
        self.put(slot, record)

    def pop(self, root):
        records = self.records
        tail = self.get(len(records) - 1) if len(records) > 1 else root
        records.pop()
        if records:
            self.sift(0, tail)
        self.stats["heap_pops"] += 1
        return root

    def push(self, record):
        records = self.records
        slot = len(records)
        records.append(None)
        while slot:
            parent = (slot - 1) // 2
            prior = self.get(parent)
            if prior <= record:
                break
            self.put(slot, prior)
            slot = parent
        self.put(slot, record)
        self.stats["heap_pushes"] += 1


class HeapFallback(Exception):
    """The selector can continue with a charged full-score pass."""


def ceil_ratio_envelope(a, b, exponent, lam):
    if a == 0. and b == 0.:
        return 0.
    return nextafter(ldexp(a, exponent) + nextafter(lam * b, inf), inf)


class ScoreDomain:
    """Shared finite binary64 domain for directed rank-score projection."""

    def __init__(self, a, b, e):
        self.min_a = np.where(a > 0., a, inf).min(axis=1)
        self.min_b = np.where(b > 0., b, inf).min(axis=1)
        self.min_exponent = e.min(axis=1)
        if np.any(e < 0):
            raise HeapFallback("negative coefficient exponent")

    def parameters(self, normalization):
        t, z, scale = normalization
        with np.errstate(over="ignore", under="ignore"):
            raw_t = np.ldexp(t, scale)
            lam = up(raw_t / z)
            low_a = self.min_a / t
            low_scaled_a = np.ldexp(low_a, self.min_exponent - scale)
            low_b = self.min_b / z
        # Guard all positive intermediates used in the relative rounding bound.
        # The smallest positive coefficient in each head was measured at init.
        if (not np.isfinite(raw_t).all() or not np.isfinite(lam).all()
                or np.any(raw_t <= 0.) or np.any(lam <= 0.)
                or np.any(low_a < 2*TINY) or np.any(low_scaled_a < 2*TINY)
                or np.any(low_b < 2*TINY)):
            raise HeapFallback("unrepresentable or subnormal heap envelope domain")
        return raw_t, lam


class LazySelector:
    """Compute the same top batch as the binary64 full re-score.

    Every heap key encloses the real transformed numerator A+(T/Z)*B at the
    ratio at which it was evaluated, where A=RA*2**e and B=RB. Ratios may only
    decrease before reuse. Divide the old head key by current T and enlarge
    outward to cover rounding in the ordinary score A/T+B/Z. If the current
    kth score strictly exceeds this upper bound, no remaining heap entry
    can win. Positive boundaries tied within the inflation are evaluated.
    """

    def __init__(self, reader, initial, stats):
        self.data, self.stats = reader.data, stats
        a, b, e = self.data.coeff[RA], self.data.coeff[RB], self.data.exponent
        self.domain = ScoreDomain(a, b, e)
        _, lam = self.domain.parameters(initial)
        with np.errstate(over="ignore"):
            upper = np.where((a == 0.) & (b == 0.), 0.,
                             up(np.ldexp(a, e) + up(lam[:, None] * b)))
        if not np.isfinite(upper).all():
            raise HeapFallback("unrepresentable initial heap envelope")
        self.heaps = [BinaryHeap([(-float(value), p) for p, value in enumerate(row)], stats)
                      for row in upper]
        self.previous_lam = lam
        stats["heap_initialized_records"] += upper.size

    def select(self, reader, live_count, take, normalization):
        t, z, scale = normalization
        raw_t, lam = self.domain.parameters(normalization)
        if np.any(lam > self.previous_lam):
            raise HeapFallback("rounded T/Z increased")
        self.previous_lam = lam
        touched = set()
        candidates = {}
        emptied = []
        evaluation_start = self.stats["heap_score_evaluations"]
        budget = 3 * live_count * self.data.heads // 4
        for h, heap in enumerate(self.heaps):
            a, b, e = self.data.coeff[RA, h], self.data.coeff[RB, h], self.data.exponent[h]
            head_t, head_z = float(t[h]), float(z[h])
            head_raw_t, head_lam, head_scale = float(raw_t[h]), float(lam[h]), int(scale[h])
            head_best, refresh = [], []
            while heap.records:
                root = heap.get(0)
                neg_bound, page = root
                bound = -neg_bound
                if len(head_best) == take:
                    kth_score, opposite_id = head_best[0]
                    projected = nextafter(nextafter(bound / head_raw_t, inf) * SLACK_FACTOR, inf)
                    if projected < kth_score or (bound == kth_score == 0. and page > -opposite_id):
                        break
                heap.pop(root)
                self.stats["heap_mask_reads"] += 1
                if not reader.closed[page]:
                    self.stats["heap_stale_closed_pops"] += 1
                    continue
                if self.stats["heap_score_evaluations"] - evaluation_start >= budget:
                    raise HeapFallback("screening reached 75% of a full coefficient scan")
                touched.add(page)
                self.stats["heap_score_evaluations"] += 1
                reader.ledger["coefficient_read_bytes"] += RANK_LANES
                mass, distortion, exponent = float(a[page]), float(b[page]), int(e[page])
                key = ceil_ratio_envelope(mass, distortion, exponent, head_lam)
                exact = ldexp(mass / head_t, exponent - head_scale) + distortion / head_z
                if not isfinite(exact) or not isfinite(key):
                    raise HeapFallback("unrepresentable updated heap score")
                refresh.append((-key, page))
                self.stats["heap_journal_records"] += 1
                row = (exact, -page)
                if len(head_best) != take:
                    heapq.heappush(head_best, row)
                elif row > head_best[0]:
                    heapq.heapreplace(head_best, row)
            if len(head_best) != take:
                raise AssertionError("head heap lost a live page")
            emptied.append((heap, refresh))
            for exact, opposite_id in head_best:
                page = -opposite_id
                candidates[page] = max(exact, candidates.get(page, 0.))
            self.stats["heap_head_winner_records"] += len(head_best)
        items = sorted(candidates, key=lambda p: (-candidates[p], p))
        taken = set(items[:take])
        for heap, entries in emptied:
            self.stats["heap_journal_restore_records"] += len(entries)
            for row in entries:
                if row[1] not in taken:
                    heap.push(row)
        self.stats["heap_union_records"] += len(candidates)
        self.stats["lazy_exact_batches"] += 1
        self.stats["lazy_live_coefficient_opportunities"] += live_count * self.data.heads
        self.stats["lazy_live_pages"] += live_count
        self.stats["lazy_fully_unread_pages"] += live_count - len(touched)
        self.stats["lazy_screened_head_page_lanes"] += live_count * self.data.heads - (
            self.stats["heap_score_evaluations"] - evaluation_start)
        reader.ledger["selection_bytes"] += 4 * take
        return np.array(items[:take], dtype=int)


class VectorEnvelopeSelector:
    """Exact candidate selection using a contiguous, one-f64-per-page envelope.

    The ratio cap for each checkpoint dominates growth in either term for
    every head. A common cumulative factor grows by at least that cap.
    Divide refreshed page envelopes by the current factor, so one key scan
    suffices to bound every stale page, even with different refresh epochs.
    """

    def __init__(self, reader, initial, planes, stats):
        group = reader.data
        self.domain = ScoreDomain(group.coeff[RA], group.coeff[RB], group.exponent)
        self.previous_t, _ = self.domain.parameters(initial)
        self.previous_z = initial[1]
        self.factor = 1.
        self.keys = self.scaled_upper(planes.max(axis=0))
        self.stats = stats
        stats["vector_initialized_records"] = group.npages
        reader.ledger["selection_bytes"] += 8 * group.npages

    def scaled_upper(self, risk):
        # With positive rounded intermediates normal, multiplying the
        # canonical score by SLACK_FACTOR bounds the real score from above.
        upper = np.where(risk == 0., 0., up(up(risk * SLACK_FACTOR) / self.factor))
        if not np.isfinite(upper).all():
            raise HeapFallback("unrepresentable page-envelope key")
        return upper

    def select(self, reader, live, take, normalization):
        group = reader.data
        t, _ = self.domain.parameters(normalization)
        z = normalization[1]
        with np.errstate(over="ignore"):
            caps = up(np.r_[self.previous_t / t, self.previous_z / z])
            growth = float(caps.max())
            if growth > 1.:
                self.factor = nextafter(self.factor * growth, inf)
            if not isfinite(self.factor):
                raise HeapFallback("unrepresentable cumulative page-envelope factor")
            stale = self.keys[live]
            bound = np.where(stale == 0., 0., up(up(stale * self.factor) * SLACK_FACTOR))
        self.previous_t, self.previous_z = t, z

        # Pick a seed with the largest upper endpoints, then evaluate every
        # unopened page still able to tie or beat the resulting kth score.
        cut = len(live) - take
        seed = np.argpartition(bound, cut)[cut:]
        positive_seed = seed[bound[seed] > 0.]
        seed_ids = live[positive_seed]
        seed_scores = score_planes(group, seed_ids, normalization).max(axis=0)
        threshold = seed_scores.min() if len(positive_seed) == take else 0.
        uncertain = (bound >= threshold) & (bound > 0.)
        uncertain[positive_seed] = False
        extra_ids = live[uncertain]
        extra_scores = score_planes(group, extra_ids, normalization).max(axis=0)
        candidates = np.r_[seed_ids, extra_ids]
        risk = np.r_[seed_scores, extra_scores]
        evaluated = len(candidates)
        self.stats["vector_score_evaluations"] += group.heads * evaluated
        self.stats["vector_live_pages"] += len(live)
        self.stats["vector_fully_unread_pages"] += len(live) - evaluated
        self.stats["vector_exact_batches"] += 1
        self.stats["vector_full_coefficient_batches"] += int(evaluated == len(live))
        reader.ledger["coefficient_read_bytes"] += RANK_LANES * group.heads * evaluated
        reader.ledger["selection_bytes"] += (group.npages + (8 + RECORD) * len(live) +
                                              (8 + RECORD) * evaluated + 4 * take)
        if threshold == 0.:
            # Zero upper endpoints imply an exact zero on the guarded
            # domain. Page IDs resolve these ties without coefficient reads.
            zeros = live[bound == 0.][:take]
            candidates = np.r_[candidates, zeros]
            risk = np.r_[risk, np.zeros(len(zeros))]
        self.stats["vector_candidate_sort_input_records"] += len(candidates)
        self.keys[candidates[:evaluated]] = self.scaled_upper(risk[:evaluated])
        return candidates[np.lexsort((candidates, -risk))][:take]


def policy_report(reader, stats, result, output, trace, start, chosen_head, fallbacks):
    stats["heap_entry_access_bytes"] = HEAP_ENTRY * (stats["heap_entry_reads"] + stats["heap_entry_writes"])
    # Journal records are written on pop and read on restore. Count unpacked
    # head-winner handoff and running packed max-per-page contender writes.
    stats["heap_journal_bytes"] = HEAP_ENTRY * (stats["heap_journal_records"] +
                                               stats["heap_journal_restore_records"])
    stats["heap_union_bytes"] = 2 * RECORD * (stats["heap_head_winner_records"] + stats["heap_union_records"])
    n, h = reader.data.npages, reader.data.heads
    stats["heap_peak_extra_state_bytes"] = (HEAP_ENTRY * n * h +
         HEAP_ENTRY * stats["heap_max_batch_journal_records"] +
         2 * RECORD * stats["heap_max_batch_union_records"] +
         RECORD * h * ceil(n / 32) + (5 * 8) * h) if stats["heap_initialized_records"] else 0
    transparent_extra = (stats["heap_entry_access_bytes"] + stats["heap_mask_reads"] +
                         stats["heap_journal_bytes"] + stats["heap_union_bytes"])
    result["traffic_bytes"] += transparent_extra
    stats["vector_peak_extra_state_bytes"] = (8 * n + 2 * 8 * h + 8
                                               if stats["vector_initialized_records"] else 0)
    result["state_bytes"] += (stats["head_list_peak_extra_state_bytes"] +
                             stats["heap_peak_extra_state_bytes"] + stats["vector_peak_extra_state_bytes"])
    exact_bytes = RANK_LANES * (stats["full_score_evaluations"] + stats["heap_score_evaluations"] +
                               stats["head_deferred_score_evaluations"] + stats["vector_score_evaluations"])
    result.update(policy=dict(stats), rank_coefficient_read_bytes=exact_bytes,
                  policy_modeled_heap_access_bytes=transparent_extra,
                  traffic_plus_merge_sort_model_bytes=result["traffic_bytes"] + stats["full_merge_sort_extra_bytes"],
                  elapsed_cpu_ns=perf_counter_ns() - start, chosen_head=chosen_head,
                  fallback_reasons=dict(fallbacks), batch_sha256=trace.hexdigest(),
                  output_sha256=sha256((output.astype(np.float32).view(np.uint32) >> 16)
                                       .astype("<u2").tobytes()).hexdigest(),
                  implementation="matched binary64 ranking and BF16 emitted-vector certificate")
    return result


def run_policy(group, mode, stopper=bf16_eq4_stop, forced_initial_order=None):
    """Run an arm; a stopper receives Reader and returns an accepted tuple or None."""
    exact_modes = ("every", "lazy", "vector_envelope")
    reader = Reader(group, "every" if mode in exact_modes else
                    ("two" if mode == "two" else "fixed"))
    start, trace = perf_counter_ns(), sha256()
    stats, fallbacks = Counter(), Counter()
    head, lazy, vector = None, None, None
    selection_start = perf_counter_ns()
    try:
        if group.range_failure is not None:
            raise CoefficientRangeError(group.range_failure)
        all_pages = np.arange(group.npages)
        initial = normalizers(reader)
        order, planes = full_rank(reader, all_pages, initial, stats,
                                  want_planes=mode in ("eager_head", "vector_envelope"))
        if forced_initial_order is not None:
            order = forced_initial_order.copy()
        initial_order = order.copy()
        if mode == "eager_head":
            lists = np.stack([best_ids(all_pages, s, None, stats) for s in planes])
            stats["head_list_precomputed_entries"] = lists.size
            stats["head_list_precomputation_bytes"] = (RECORD + 4) * lists.size
            stats["head_list_peak_extra_state_bytes"] = 4 * lists.size
            reader.ledger["selection_bytes"] += stats["head_list_precomputation_bytes"]
        if mode == "deferred_head":
            stats["head_list_peak_extra_state_bytes"] = (8 + 8 + 8) * group.heads
        if mode == "lazy":
            try:
                lazy = LazySelector(reader, initial, stats)
            except HeapFallback as exc:
                fallbacks[str(exc)] += 1
        if mode == "vector_envelope":
            try:
                vector = VectorEnvelopeSelector(reader, initial, planes, stats)
            except HeapFallback as exc:
                fallbacks[str(exc)] += 1
        stats["selector_cpu_ns"] += perf_counter_ns() - selection_start

        checkpoints = [ceil(i * group.npages / 32) for i in range(33)]
        for i, opened in enumerate(checkpoints):
            accepted = stopper(reader)
            if accepted is not None:
                output, bound, error = accepted
                base = reader.report(output, bound, error)
                return policy_report(reader, stats, base, output, trace, start, head, fallbacks), output, initial_order
            if i == 32:
                raise CoefficientRangeError("full expansion requires a new precision pass")
            take = checkpoints[i+1] - opened
            if not take:
                continue
            selection_start = perf_counter_ns()
            live_count = group.npages - opened
            if i and mode in exact_modes and live_count == take:
                # Membership is known. Both exact arms issue in page-ID order.
                picked = np.flatnonzero(reader.closed)
                reader.ledger["selection_bytes"] += group.npages + 4 * take
                stats["all_remaining_selection_batches"] += 1
            elif i and mode in exact_modes:
                current = normalizers(reader)
                prior_journal, prior_union = stats["heap_journal_records"], stats["heap_union_records"]
                if lazy is not None:
                    try:
                        picked = lazy.select(reader, live_count, take, current)
                    except HeapFallback as exc:
                        stats["lazy_switch_to_full_events"] += 1
                        fallbacks[str(exc)] += 1
                        lazy = None
                if vector is not None:
                    try:
                        picked = vector.select(reader, np.flatnonzero(reader.closed), take, current)
                    except HeapFallback as exc:
                        stats["vector_switch_to_full_events"] += 1
                        fallbacks[str(exc)] += 1
                        vector = None
                if lazy is None and vector is None:
                    if mode == "vector_envelope":
                        stats["vector_full_fallback_batches"] += 1
                    if mode == "lazy":
                        stats["lazy_full_fallback_batches"] += 1
                    picked, _ = full_rank(reader, np.flatnonzero(reader.closed), current, stats, take=take)
                stats["heap_max_batch_journal_records"] = max(stats["heap_max_batch_journal_records"],
                                                         stats["heap_journal_records"] - prior_journal)
                stats["heap_max_batch_union_records"] = max(stats["heap_max_batch_union_records"],
                                                       stats["heap_union_records"] - prior_union)
            else:
                if i == 16 and mode == "two":
                    order, _ = full_rank(reader, np.flatnonzero(reader.closed), normalizers(reader), stats)
                if i == 16 and mode in ("eager_head", "deferred_head"):
                    head = int(np.argmax(reader.bounds()[2]))
                    if mode == "eager_head":
                        order = lists[head, reader.closed[lists[head]]]
                        stats["head_list_switch_filter_bytes"] = 5 * group.npages + 4 * len(order)
                        reader.ledger["selection_bytes"] += stats["head_list_switch_filter_bytes"]
                    else:
                        ids = np.flatnonzero(reader.closed)
                        t, z, scale = (vec[head] for vec in initial)
                        risk = np.ldexp(group.coeff[RA, head, ids] / t, group.exponent[head, ids] - scale)
                        risk += group.coeff[RB, head, ids] / z
                        order = best_ids(ids, risk, None, stats)
                        stats["head_deferred_score_evaluations"] += len(ids)
                        reader.ledger["rankings"] += 1
                        reader.ledger["coefficient_read_bytes"] += RANK_LANES * len(ids)
                        reader.ledger["selection_bytes"] += group.npages + (RECORD + 4) * len(ids)
                    stats["head_switches"] += 1
                picked, order = order[:take], order[take:]
            stats["selector_cpu_ns"] += perf_counter_ns() - selection_start
            if len(picked) != take:
                raise AssertionError("selector returned the wrong batch size")
            trace.update(take.to_bytes(4, "little"))
            trace.update(picked.astype("<u4").tobytes())
            reader.expand(picked)
    except CoefficientRangeError as exc:
        fallbacks[str(exc)] += 1
        base, output = precision_completion(reader, str(exc))
        return policy_report(reader, stats, base, output, trace, start, head, fallbacks), output, None


def fixture(world, flavor):
    width, page_rows, count = 128, 32, 512
    prefix = count * page_rows
    q = np.zeros((6, width))
    k = np.zeros((prefix + 1, width))
    v = np.zeros_like(k)
    signs = np.tile([1.0, -1.0], 16)
    tile = np.tile(signs, count)
    v[:prefix, 0] = tile
    for i in range(6):
        q[i, i % 4] = (249 + i) / 32
    for i in range(4):
        k[:prefix // 2, i] = tile[:prefix // 2] * 8
        block = slice((256 + i * 64) * page_rows, (320 + i * 64) * page_rows)
        k[block, i] = tile[block] * 4.5
    sparse = np.concatenate(([8.0, -8.0], np.zeros(30)))
    k[:prefix // 2, world] = np.tile(sparse, count // 2)
    if flavor in ("dense", "blurred"):
        rng = np.random.default_rng(45)
        q[:, 4:] = rng.choice((-1, 1), (len(q), width - 4)) * 2**-12
        for matrix, first, amplitude in ((k, 4, 2**-12), (v, 1, 1)):
            pairs = rng.choice((-1, 1), (prefix // 2, width - first))
            matrix[:prefix:2, first:] = amplitude * pairs
            matrix[1:prefix:2, first:] = -amplitude * pairs
    if flavor == "blurred":
        for i in range(6):
            q[i, (i + 1) % 4] = .5
            q[i, (i + 2) % 4] = -.375
            q[i, (i + 3) % 4] = .25
    for array in (q, k, v):
        assert np.array_equal(array, emit_bf16(array))
    return q, k, v, prefix


def score_range_oracle(group, prefix):
    """Give Eq. 4 a free outward raw-score range per query, head and closed page."""
    q, k = group.q, group.keys[:prefix]
    score = q @ k.T / sqrt(q.shape[1])
    left, right = scores(q, k)
    all_starts = np.arange(0, prefix, rekv.PAGE)

    def minmax(a):
        return np.minimum.reduceat(a, all_starts, axis=1), np.maximum.reduceat(a, all_starts, axis=1)

    nominal_lo, nominal_hi = minmax(score)
    ll, ul = minmax(left)
    lh, uh = minmax(right)

    def nominal(header, query, ids, mean_scores=None):
        if mean_scores is None:
            mean_scores = query @ header.key[ids].T / sqrt(query.shape[1])
        return mean_scores, np.maximum(nominal_hi[:, ids] - mean_scores, mean_scores - nominal_lo[:, ids])

    def directed(query, key_minimum, key_maximum):
        return (ll, lh), (ul, uh)

    tight = copy(group)
    with patch.object(rekv, "nominal_geometry", nominal), patch.object(rekv, "box_scores", directed):
        tight.coeff, shift, tight.exponent = rekv.make_terms(tight.header, q, group.keys[prefix:], group.vhi)
    if not np.array_equal(shift, tight.shift):
        raise AssertionError("score-range diagnostic changed the global shift")
    tight.initial = rekv.exact_sum(tight.coeff, tight.exponent)
    return tight


def show_group(label, group, prefix, geometry):
    methods, order = {}, None
    for mode in METHODS:
        methods[mode], _, initial = run_policy(group, mode)
        if initial is not None:
            if order is not None:
                assert np.array_equal(initial, order)
            order = initial
    for a, b in (("eager_head", "deferred_head"), ("every", "lazy"), ("every", "vector_envelope")):
        for field in ("batch_sha256", "output_sha256", "issued_per_head", "opened_prompt_rows"):
            assert methods[a][field] == methods[b][field], (label, a, b, field)
    if geometry:
        tight = score_range_oracle(group, prefix)
        for mode, held_order in (("range_same_order", order), ("range_and_order", None)):
            methods[mode], _, _ = run_policy(tight, "fixed", forced_initial_order=held_order)
    return {**label, "pages": group.npages, "dense_kv_bytes": len(group.keys) * 4 * group.width,
            "directed_certified_group": group.reference is not None, "methods": methods}


def load_manifest(manifest_path):
    payload = manifest_path.read_bytes()
    if sha256(payload).hexdigest() != MANIFEST_SHA256["fresh"]:
        raise ValueError("unexpected fresh decoder manifest digest")
    return json.loads(payload)


def decoder_jobs(args):
    manifest = load_manifest(args.manifest)
    for prompt in manifest["prompts"]:
        if args.prompt and args.prompt not in prompt["id"]:
            continue
        folder = args.captures / prompt["id"]
        payload = (folder / "token_ids.npy").read_bytes()
        if sha256(payload).hexdigest() != prompt["token_file_sha256"]:
            raise ValueError("fresh token file hash mismatch")
        tokens = np.load(BytesIO(payload), allow_pickle=False)
        if sha256(tokens[:prompt["prefill_length"]].astype("<u4").tobytes()).hexdigest() != prompt["prefill_sha256_le_u32"]:
            raise ValueError("fresh prefill digest mismatch")
        for query in prompt["queries"]:
            digest = sha256(tokens[:query["position"]+1].astype("<u4").tobytes()).hexdigest()
            if digest != query["prefix_sha256_le_u32_through_local_token"]:
                raise ValueError("fresh query-prefix digest mismatch")
        hashes = prompt["layer_file_sha256"]
        if sha256(b"".join(bytes.fromhex(hashes[p]) for p in sorted(hashes))).hexdigest() != prompt["layers_sha256"]:
            raise ValueError("fresh layer-set digest mismatch")
        for layer in args.layers:
            name = f"layer_{layer:02d}.npz"
            with verified_layer(folder / name, hashes) as arrays:
                q, kw, vw, positions = [arrays[key] for key in ("q", "k", "v", "query_positions")]
            assert positions.tolist() == prompt["query_positions"] and q.shape == (4, 12, 128)
            assert kw.shape == vw.shape == (prompt["length"], 2, 128)
            assert all(array.dtype == np.uint16 for array in (q, kw, vw))
            prefix = prompt["prefill_length"]
            for group in args.groups:
                k, v = expand_bf16(kw[:, group]), expand_bf16(vw[:, group])
                header = Header.build(k, v, prefix)
                for slot in args.slots:
                    p = int(positions[slot])
                    label = {"workload": prompt["workload"], "prompt": prompt["id"], "layer": layer,
                             "kv_group": group, "position": p, "offset": p - prefix, "sha256": hashes[name]}
                    query = expand_bf16(q[slot, 6*group:6*group+6])
                    if args.audit and layer == 13 and slot == 0 and group == 0 and prompt["cohort"] == "original":
                        reference = dense_reference_bounds(query, k[:p+1], v[:p+1])
                    else:
                        reference = None
                    yield label, Group(header, query, k[:p+1], v[:p+1], prefix, reference), prefix


def summary(rows):
    cohorts = defaultdict(list)
    for row in rows:
        cohorts[row["workload"]].append(row)
    if any(r["workload"] in ("pg19", "ruler") for r in rows):
        cohorts["decoder_all"] = [r for r in rows if r["workload"] in ("pg19", "ruler")]
    output = {}
    for workload, cell in cohorts.items():
        groups, methods = len(cell), {}
        for mode in cell[0]["methods"]:
            method = [r["methods"][mode] for r in cell]
            policies = [r["policy"] for r in method]
            dense = np.array([r["dense_kv_bytes"] for r in cell])
            raw = np.array([r["ledger"]["raw_bf16_bytes"] for r in method])
            traffic = np.array([r["traffic_bytes"] for r in method])
            opens = np.array([r["opened_blocks"] for r in method])
            methods[mode] = {
                "median_opened": float(np.median(opens)), "mean_opened": float(np.mean(opens)),
                "min_opened": int(opens.min()), "max_opened": int(opens.max()),
                "groups_opening_all": sum(r["opened_blocks"] == item["pages"] for r, item in zip(method, cell)),
                "opened_pages_total": int(opens.sum()),
                "raw_percent": float(100 * raw.sum() / dense.sum()),
                "traffic_percent": float(100 * traffic.sum() / dense.sum()),
                "traffic_plus_merge_sort_model_percent": float(100 *
                    sum(r["traffic_plus_merge_sort_model_bytes"] for r in method) / dense.sum()),
                "rank_coefficient_read_bytes": sum(r["rank_coefficient_read_bytes"] for r in method),
                "raw_bf16_bytes": int(raw.sum()), "traffic_bytes": int(traffic.sum()),
                "median_peak_state_bytes": float(np.median([r["state_bytes"] for r in method])),
                "heap_entry_access_bytes": sum(r.get("heap_entry_access_bytes", 0) for r in policies),
                "head_list_precomputed_entries": sum(r.get("head_list_precomputed_entries", 0) for r in policies),
                "sort_input_records": sum(r.get("sort_input_records", 0) for r in policies),
                "head_switches": sum(r.get("head_switches", 0) for r in policies),
                "full_score_evaluations": sum(r.get("full_score_evaluations", 0) for r in policies),
                "heap_score_evaluations": sum(r.get("heap_score_evaluations", 0) for r in policies),
                "lazy_exact_batches": sum(r.get("lazy_exact_batches", 0) for r in policies),
                "lazy_live_pages": sum(r.get("lazy_live_pages", 0) for r in policies),
                "lazy_fully_unread_pages": sum(r.get("lazy_fully_unread_pages", 0) for r in policies),
                "vector_exact_batches": sum(r.get("vector_exact_batches", 0) for r in policies),
                "vector_full_coefficient_batches": sum(r.get("vector_full_coefficient_batches", 0) for r in policies),
                "vector_live_pages": sum(r.get("vector_live_pages", 0) for r in policies),
                "vector_fully_unread_pages": sum(r.get("vector_fully_unread_pages", 0) for r in policies),
                "fallback_rank_batches": sum(r.get("lazy_full_fallback_batches", 0) +
                                             r.get("vector_full_fallback_batches", 0) for r in policies),
                "fallback_raw_groups": sum("precision_completion" in r for r in method),
                "selector_cpu_ms_median": float(np.median([r.get("selector_cpu_ns", 0) for r in policies])) / 1e6,
                "reader_cpu_ms_median": float(np.median([r["elapsed_cpu_ns"] for r in method])) / 1e6,
            }
        output[workload] = {"groups": groups, "methods": methods}
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=REPO / "artifacts/kv_decoder_fresh_continuation_manifest.json")
    parser.add_argument("--captures", type=Path, default=CAPTURES)
    parser.add_argument("--result", type=Path, required=True)
    parser.add_argument("--layers", type=int, nargs="+", default=(0, 13, 27))
    parser.add_argument("--slots", type=int, nargs="+", default=(0, 1, 2, 3))
    parser.add_argument("--groups", type=int, nargs="+", default=(0, 1))
    parser.add_argument("--prompt", default="")
    parser.add_argument("--suite", choices=("all", "fixture", "decoder"), default="all")
    parser.add_argument("--geometry", action="store_true")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()

    rows = []
    if args.suite != "decoder":
        for flavor in ("axis", "dense", "blurred"):
            headers = None
            for world in range(4):
                q, k, v, prefix = fixture(world, flavor)
                header = Header.build(k, v, prefix)
                digest = tuple(value.tobytes() for value in vars(header).values())
                assert not headers or digest == headers
                headers = digest
                ref = dense_reference_bounds(q, k, v) if args.audit and world == 0 else None
                label = {"workload": flavor, "world": world}
                result = show_group(label, Group(header, q, k, v, prefix, ref), prefix, args.geometry)
                assert result["methods"]["eager_head"]["chosen_head"] % 4 == world
                if flavor != "blurred":
                    assert result["methods"]["eager_head"]["opened_blocks"] == 320
                    assert result["methods"]["two"]["opened_blocks"] == 320
                rows.append(result)
                print(label, {k: r["opened_blocks"] for k, r in result["methods"].items()}, flush=True)
    if args.suite != "fixture":
        for label, group, prefix in decoder_jobs(args):
            result = show_group(label, group, prefix, args.geometry)
            rows.append(result)
            print(label, {k: r["opened_blocks"] for k, r in result["methods"].items()}, flush=True)
    got = {"numpy": np.__version__, "source_commit": "9b59006984f7f5e2cd169f8103054fa6bbd6ad8e",
           "replay_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
           "manifest_sha256": MANIFEST_SHA256["fresh"], "summary": summary(rows), "groups": rows}
    args.result.write_text(json.dumps(got, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
