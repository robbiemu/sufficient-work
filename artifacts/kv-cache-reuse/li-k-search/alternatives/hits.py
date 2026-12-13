"""Buy ranked dyadic envelopes and compare shared Li samples with a separately filled field."""
from bisect import bisect_right
from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import struct

import numpy as np

from chain import (BF_UNIT, DIMENSION, LINE, Purchaser, SOURCE_ROW, buy_headers,
                   coefficient, exact_dot, snapshot)
from gaps import GapTape
from chain_replay import SEED, as_words, bf_units, fixture, independent_matrix, ticks_for_exponential


def rank_shells(n, backward):
    start = 0
    width = 1
    while start < n:
        end = min(n, start + width)
        yield (n - end, n - start) if backward else (start, end)
        start = end
        width *= 2


class RankedPool:
    def __init__(self, index, source, queries):
        self.index, self.source, self.queries = index, source, queries
        self.key_cache = {}
        self.bought_values = set()
        self.roots = []
        self.starts = []
        all_headers = []
        for q in queries:
            self.n, roots = buy_headers(index, q)
            if roots is None:
                raise ValueError("the ranked retrieval fixture requires a passing cone gate")
            all_headers.append(roots)
        offset = 0
        self.cells = []
        for root_number, root in enumerate(all_headers[0]):
            n, _, _, perm, _ = root
            directions = [headers[root_number][4] for headers in all_headers]
            self.roots.append(perm)
            self.starts.append(offset)
            cuts = {0, n}
            for backward in set(directions):
                for start, end in rank_shells(n, backward):
                    cuts.update([start, end])
            cuts = sorted(cuts)
            for left, right in zip(cuts, cuts[1:]):
                self.cells.append((offset + left, offset + right, directions))
            offset += n
        assert offset == self.n

    def entry(self, slot):
        if slot not in self.key_cache:
            i = bisect_right(self.starts, slot) - 1
            address = self.roots[i] + 4 * (slot - self.starts[i])
            row_id, = struct.unpack("<I", self.index.get(address, 4))
            key = np.frombuffer(self.source.get(row_id * SOURCE_ROW.itemsize, DIMENSION * 2), dtype="<u2")
            self.key_cache[slot] = (row_id, tuple(exact_dot(q, key) for q in self.queries))
        return self.key_cache[slot]

    def buy_value(self, row_id):
        if row_id not in self.bought_values:
            self.source.get(row_id * SOURCE_ROW.itemsize + DIMENSION * 2, DIMENSION * 2)
            self.bought_values.add(row_id)

    def caps(self, bits):
        ends = []
        for start, end, directions in self.cells:
            best = tuple(self.entry(end - 1 if reverse else start)[1][h]
                         for h, reverse in enumerate(directions))
            ends.append(best)
        maxima = [max(a[h] for a in ends) for h in range(len(self.queries))]
        cap = [[Fraction(min(1 << bits, coefficient(z - m, bits) + 2), 1 << bits)
                for z, m in zip(scores, maxima, strict=True)] for scores in ends]
        return maxima, cap


def is_hit(tape, slot, difference, tau):
    for bits in range(32, tape.precision_limit + 1, 32):
        score_bits = bits + tau.denominator.bit_length() + 8
        approx = coefficient(difference, score_bits)
        unit = 1 << score_bits
        low = min(Fraction(1), Fraction(approx, unit) / tau)
        if low == 1:
            return True
        high = min(Fraction(1), Fraction(approx + 2, unit) / tau)
        left, right = tape.interval(slot, bits)
        if right <= low:
            return True
        if left > high:
            return False
    raise ArithmeticError("an exact hit comparison reached the replay precision guard")


def collect(rows, raw_bytes, index_bytes, queries, active, seed):
    queries = [tuple(int(a) for a in q) for q in queries]
    if any(len(q) != DIMENSION for q in queries):
        raise ValueError("a query has 128 coordinates")
    raw, index = Purchaser(raw_bytes), Purchaser(index_bytes)
    pool = RankedPool(index, raw, queries)
    taus = [Fraction(1, 1 << level) for level in range(len(active))]
    # Absolute cap arithmetic needs only a grid fine compared with the smallest threshold/n.
    bits = pool.n.bit_length() + len(active) + 8
    maxima, cap = pool.caps(bits)
    tape = GapTape(seed, horizon=pool.n)
    cap_grid = 1 << max(64, 2 * pool.n.bit_length())
    proposal_ticks = [0] * len(pool.cells)
    installed = set()
    results = []
    for tau, enabled in zip(taus, active, strict=True):
        selected = [h for h, works in enumerate(enabled) if works]
        for j, (start, end, _) in enumerate(pool.cells):
            rate = min(Fraction(1), max(cap[j][h] / tau for h in selected))
            inflated = -(-(rate.numerator * cap_grid) // rate.denominator)
            proposal_ticks[j] = max(proposal_ticks[j], inflated)
            installed.update(tape.advance(start, end, rate))
        hits = [set() for _ in queries]
        for slot in sorted(installed):
            row_id, dots = pool.entry(slot)
            for h in selected:
                if is_hit(tape, slot, dots[h] - maxima[h], tau):
                    hits[h].add(row_id)
                    pool.buy_value(row_id)
        results.append(hits)
    paid = tape.receipt()
    proposal_mean = Fraction(sum((b - a) * p for (a, b, _), p in zip(
        pool.cells, proposal_ticks, strict=True)), cap_grid)
    result = {
        "head_count": len(queries), "synthetic_pool_rows": pool.n,
        "pool_includes_all_rows_without_a_local_window": True,
        "taus": [str(tau) for tau in taus], "active_heads": active, "common_rank_cells": len(pool.cells),
        "seed": seed, "proposed_slots": len(installed), "paid_original_keys": len(pool.key_cache),
        "paid_original_values": len(pool.bought_values),
        "index_read_B": index.paid(), "source_read_B": raw.paid(),
        "total_cache_read_B": index.paid() + raw.paid(), "dense_KV_read_B": len(raw_bytes),
        "supplied_query_B": len(queries) * DIMENSION * 2, "source_entropy_B": paid["random_bits"] // 8,
        "entropy_charged_as_128B_stream": LINE * ((paid["random_bits"] + 8 * LINE - 1) // (8 * LINE)),
        "gap_requests": paid["gap_requests"], "precision_exits": paid["precision_exits"],
        "expected_proposals_ceil_milli": -(-(proposal_mean.numerator * 1000) // proposal_mean.denominator),
        "hit_counts_by_level": [[len(head) for head in level] for level in results],
        "hit_id_sha256_by_level": [[sha256(np.asarray(sorted(head), dtype="<u4").tobytes()).hexdigest()
                                    for head in level] for level in results],
    }
    assert paid["proposals"] == len(installed)
    expectation_lower = check_dense(rows, queries, active, taus, results, tape)
    assert proposal_mean <= 2 * expectation_lower + 1
    assert tape.receipt() == paid
    result["sum_terminal_expected_hits_floor_milli"] = (1000 * expectation_lower.numerator) // expectation_lower.denominator
    result["dense_memberships_matched"] = sum(sum(level) for level in active) * len(rows)
    return result


def check_dense(rows, queries, active, taus, found, tape):
    """Freeze the live receipt, fill its conditional survivors and check every active pair."""
    done = tape.complete(len(rows))
    keys, key_shift = independent_matrix(rows["key"])
    slots = []
    cursor = 0
    for bit in reversed(range(len(rows).bit_length())):
        n = 1 << bit
        if len(rows) & n:
            block = keys[cursor:cursor + n]
            slots.extend(cursor + np.argsort(np.sum(block, axis=1), kind="stable"))
            cursor += n
    marks = [done.interval(slot, 88) for slot in range(len(rows))]
    precision, guard = 100, 384
    unit = 1 << precision
    root_floor = isqrt(DIMENSION << (2 * guard))
    terminal_expectation = Fraction(0)
    for h, q in enumerate(queries):
        q_shift = min(((abs(v) & -abs(v)).bit_length() - 1 for v in q if v), default=0)
        qint = np.asarray([v >> q_shift for v in q], dtype=object)
        scores = keys @ qint
        maximum = int(max(scores))
        lookup = {}
        for score in np.unique(scores):
            deficit = (maximum - int(score)) << (q_shift + key_shift)
            lookup[int(score)] = ticks_for_exponential(deficit, precision, root_floor, guard)
        weights = [lookup[int(s)] for s in scores]
        achieved = []
        for j, tau in enumerate(taus):
            if not active[j][h]:
                assert not found[j][h]
                continue
            achieved.append(tau)
            for slot, row_id in enumerate(slots):
                left, right = marks[slot]
                lo, hi = weights[int(row_id)]
                low, high = min(Fraction(1), Fraction(lo, unit) / tau), min(Fraction(1), Fraction(hi, unit) / tau)
                if right <= low:
                    hit = True
                elif left > high:
                    hit = False
                else:
                    raise AssertionError("dense observer needs a finer mark or exponential interval")
                assert hit == (int(row_id) in found[j][h])
        if achieved:
            final_tau = min(achieved)
            terminal_expectation += sum(min(Fraction(1), Fraction(lo, unit) / final_tau) for lo, _ in weights)
    return terminal_expectation


def main():
    count = 16384
    rows = fixture(count)
    raw, index, writer = snapshot(rows)
    pattern = 1.0 + (np.arange(DIMENSION) % 4) / 4
    queries = [tuple(bf_units(x) for x in as_words(scale * pattern)) for scale in (4096, -4096, 2048, -2048)]
    on = [[True, True, True, True], [True, False, True, True], [False, False, True, True]]
    peaked = collect(rows, raw, index, queries, on, SEED + 80)
    uniform = fixture(1024)
    uraw, uindex, _ = snapshot(uniform)
    flat = collect(uniform, uraw, uindex, [tuple([0] * DIMENSION)], [[True]], SEED + 81)
    assert flat["proposed_slots"] == flat["paid_original_values"] == len(uniform)
    result = {"concentrated": peaked, "writer_for_concentrated": writer,
              "uniform_first_Li_level": flat,
              "scope": "fresh-field law assumes fair independent bits; seeded checks of requested masks; no Li stopping rule or wall time"}
    target = Path(__file__).with_name("hit-receipt.json")
    target.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
