"""Replay the paid categorical reader and verify every proposal using original dense rows."""
import argparse
from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt

import numpy as np

from packed import (BF_UNIT, DIMENSION, GRID, HERE, KEY_BYTES, LINE, MEAN_DRAWS,
                    MEDIAN_BATCH, MEDIAN_DRAWS, SOURCE_ROW, Backing, Head, Purchaser,
                    accept, publish)
from chain import bf_units
from chain_replay import (SEED, as_words, fixture, independent_matrix, outward_sqrt,
                          queries, ticks_for_exponential)
from prefix_compare import adaptive_query, price, seal_checkpoints


def digest(data):
    return sha256(data).hexdigest()


def native_query(q):
    words = as_words([float(Fraction(x, BF_UNIT)) for x in q])
    assert tuple(bf_units(w) for w in words) == tuple(q)
    return words.tobytes()


def round_grid(ticks):
    """Independent exact round of signed 2^-149 units by significand and remainder."""
    mag = abs(ticks)
    if mag < (1 << 23):
        absolute = mag
    else:
        shift = max(0, mag.bit_length()-24)
        mantissa, remainder = divmod(mag, 1 << shift)
        twice = 2*remainder
        if twice > 1 << shift or (twice == 1 << shift and mantissa & 1):
            mantissa += 1
        if mantissa == 1 << 24:
            mantissa >>= 1
            shift += 1
        absolute = ((shift+1) << 23) + mantissa - (1 << 23)
    assert absolute <= 0x7f7f0000
    return absolute | (1 << 31) if ticks < 0 and absolute else absolute


class DenseInputs:
    def __init__(self, rows):
        self.n = len(rows)
        self.keys, self.ks = independent_matrix(rows["key"])
        self.values, self.vs = independent_matrix(rows["value"])
        self.energies = np.sum(self.values*self.values, axis=1)
        self.absmax = np.max(np.abs(self.values), axis=0)
        self.orders = {}
        start = 0
        for bit in reversed(range(self.n.bit_length())):
            size = 1 << bit
            if self.n & size:
                block = self.keys[start:start+size]
                self.orders[size] = start + np.argsort(np.sum(block, axis=1), kind="stable")
                start += size

    def check_output(self, ids, words, median):
        batches = []
        if median:
            for start in range(0, MEDIAN_DRAWS, MEDIAN_BATCH):
                subset = self.values[ids[start:start+MEDIAN_BATCH]]
                low, extra = divmod(GRID, MEDIAN_BATCH)
                # Independently accumulate all sampled rows in order, including repeats.
                numer = low * np.sum(subset, axis=0, dtype=object)
                numer += np.sum(subset[:extra], axis=0, dtype=object)
                batches.append(numer)
        else:
            sampled = self.values[ids[:MEAN_DRAWS]]
            batches.append((GRID // MEAN_DRAWS) * np.sum(sampled, axis=0, dtype=object))
        expected = []
        for coordinate in zip(*batches, strict=True):
            integer = int(sorted(coordinate)[len(batches)//2]) << self.vs
            expected.append(round_grid(integer))
        assert words.tolist() == expected


class DenseHead:
    def __init__(self, inputs, q):
        self.data = inputs
        shift = min(((abs(x) & -abs(x)).bit_length()-1 for x in q if x), default=0)
        coeffs = [int(x) >> shift for x in q]
        max_key = int(np.max(np.abs(inputs.keys)))
        small = (sum(abs(x) for x in coeffs) * max_key).bit_length() < 62
        dots = inputs.keys @ np.asarray(coeffs, dtype=np.int64 if small else object)
        best = int(max(dots))
        self.best = best << (shift+inputs.ks)
        self.deficits = [(best-int(v)) << (shift+inputs.ks) for v in dots]
        self.bits = 92
        sqrt_guard = 384
        sqrt_floor = isqrt(DIMENSION << (2*sqrt_guard))
        lookup = {d: ticks_for_exponential(d, self.bits, sqrt_floor, sqrt_guard)
                  for d in set(self.deficits)}
        self.lo = [lookup[d][0] for d in self.deficits]
        self.hi = [lookup[d][1] for d in self.deficits]
        self.D = sum(self.lo)
        self.Dwidth = sum(self.hi)-self.D
        self.N = np.asarray(self.lo, dtype=object) @ inputs.values
        self.energy = sum(w*int(e) for w, e in zip(self.lo, inputs.energies, strict=True))

    def rms_upper(self, words):
        raw_units = []
        for x in words.view("<f4"):
            a, b = float(x).as_integer_ratio()
            raw_units.append(a*((1 << 149)//b))
        shift = self.data.vs+16
        if not self.energy:
            if not any(self.data.energies):
                assert not any(raw_units)
                return "0"
            if not any(raw_units):
                active = sum(w for w, e in zip(self.hi, self.data.energies) if e)
                return outward_sqrt(active, self.D)
            raise ArithmeticError("dense lower energy needs a finer enclosure")
        rho = []
        for x, num, top in zip(raw_units, self.N, self.data.absmax, strict=True):
            rho.append(abs(self.D*x - (int(num) << shift))
                       + self.Dwidth*(abs(x)+(int(top) << shift)))
        return outward_sqrt(sum(t*t for t in rho), self.D*(self.energy << (2*shift)))

    def check_transcript(self, head):
        assert self.best == head.best
        # Reconstruct tickets one original row at a time in an independently sorted order.
        ends, rows, exponents = [], [], []
        total = 0
        for span in head.spans:
            length, permutation_addr, reverse = span.root
            if permutation_addr is None:
                selected = range(span.start, span.stop)
            else:
                order = self.data.orders[length]
                if reverse:
                    order = order[::-1]
                selected = order[span.start:span.stop]
            e = span.exponent
            for row in selected:
                row = int(row)
                total += 1 << (head.J-e)
                ends.append(total)
                rows.append(row)
                exponents.append(e)
                assert (self.hi[row] << e) <= 1 << self.bits
                assert (1 << (self.bits+head.J-e)) <= (3*self.lo[row] << head.J)+(1 << self.bits)
        assert total == head.ends[-1] and sorted(rows) == list(range(self.data.n))
        overhead = Fraction(total << self.bits, self.D << head.J)
        assert overhead < 4
        ids = []
        precision = Counter()
        for ticket, row, e, hit, bits, prefix in head.trace:
            slot = bisect_right(ends, ticket)
            assert (row, e) == (rows[slot], exponents[slot])
            if bits == 0:
                assert self.deficits[row] == 0 and e == 0 and hit
            elif hit:
                assert (prefix+1) << self.bits <= self.lo[row] << (e+bits)
            else:
                assert prefix << self.bits >= self.hi[row] << (e+bits)
            precision[bits] += 1
            if hit:
                ids.append(row)
        assert ids == head.accepted
        return {"all_cap_memberships_checked": len(rows), "all_ticket_and_accept_tests_checked": len(head.trace),
                "uniform_precision_histogram": dict(sorted(precision.items())),
                "expected_proposals_per_draw_upper_millionths":
                    -((-overhead.numerator*10**6)//overhead.denominator)}


def bills(backing, heads):
    entropy_B = LINE*sum(h.entropy.blocks for h in heads)
    total = backing.raw.paid()+backing.index.paid()
    assert backing.raw.paid() == KEY_BYTES*(len(backing.keys)+len(backing.values))
    return {"original_key_read_B": KEY_BYTES*len(backing.keys),
            "original_value_read_B": KEY_BYTES*len(backing.values),
            "index_read_B": backing.index.paid(), "total_cache_read_B": total,
            "entropy_bits_requested": sum(h.entropy.used for h in heads),
            "entropy_128B_stream_read_B": entropy_B,
            "cache_plus_entropy_B": total+entropy_B,
            "supplied_query_B": len(heads)*KEY_BYTES,
            "output_write_B": len(heads)*4*DIMENSION}


def compare(rows, raw, image, prefix, qset, seed, name, tail_bits=0):
    metadata = {}
    backing = Backing(raw, image)
    heads = [Head(backing, q, seed+i, tail_bits) for i, q in enumerate(qset)]
    metadata["query_preparation"] = bills(backing, heads)
    metadata["query_preparation"].pop("output_write_B")
    outputs = {}
    for label, count, median in (("median", MEDIAN_DRAWS, True), ("mean", MEAN_DRAWS, False)):
        for head in heads:
            head.extend(count)
        issued = [h.output(median) for h in heads]
        outputs[label] = issued
        metadata[label] = bills(backing, heads) | {
            "draws_per_head": count,
            "heads": [{"branch": h.branch, "cap_spans": len(h.spans), "proposals": len(h.trace),
                       "distinct_accepted_rows": len(set(h.accepted)),
                       "accepted_ID_sha256": digest(np.asarray(h.accepted, dtype="<u4").tobytes()),
                       "output_FP32_sha256": digest(v.tobytes())} for h, v in zip(heads, issued, strict=True)]}
    # All bills above have been frozen. Only the independent observers below may see all rows.
    inputs = DenseInputs(rows)
    psource, pindex = Purchaser(raw), Purchaser(prefix)
    pwords = []
    pbranches = []
    for q in qset:
        out, details = adaptive_query(psource, pindex, q)
        pwords.append(out)
        pbranches.append(details["branch"])
    pdetails = price(psource, pindex)
    metadata["signed_prefix_spacing_64"] = pdetails | {"branches": pbranches, "heads": []}
    metadata["dense_observer"] = []
    for i, h in enumerate(heads):
        oracle = DenseHead(inputs, qset[i])
        checks = oracle.check_transcript(h)
        metadata["dense_observer"].append(checks)
        for label, median in (("median", True), ("mean", False)):
            words = outputs[label][i]
            inputs.check_output(h.accepted, words, median)
            ratio = oracle.rms_upper(words)
            record = metadata[label]["heads"][i]
            record["directed_RMS_error_ratio_upper"] = ratio
            record["within_5_percent_by_dense_check"] = Fraction(ratio) <= Fraction(1, 20)
        p_ratio = oracle.rms_upper(pwords[i])
        assert Fraction(p_ratio) <= Fraction(39, 1000)
        metadata["signed_prefix_spacing_64"]["heads"].append(
            {"output_FP32_sha256": digest(pwords[i].tobytes()), "directed_RMS_error_ratio_upper": p_ratio})
    reference = Purchaser(raw)
    full_payload = reference.get(0, len(raw))
    assert full_payload == rows.tobytes() and reference.paid() == len(raw)
    metadata.update({"name": name, "extra_tail_bits": tail_bits, "n": len(rows),
                     "source_sha256": digest(raw),
                     "key_only_index_sha256": digest(image), "prefix_index_sha256": digest(prefix),
                     "query_sha256": [digest(native_query(q)) for q in qset],
                     "seeds_by_head": [seed+i for i in range(len(qset))],
                     "dense_shared_original_KV_read_B": reference.paid()})
    if name == "matched_mixed" and len(rows) == 65536:
        prior = json.loads((HERE.parent/"alternatives/prefix-receipt.json").read_text())
        prior = next(p for p in prior["panels"] if p["rows"] == 65536 and p["spacing"] == 64
                     and p["method"] == "adaptive_ranges")
        assert prior["source_sha256"] == metadata["source_sha256"]
        assert prior["index_sha256"] == metadata["prefix_index_sha256"]
        assert pdetails == prior["four_head_shared"]
        for label, out in zip(("diffuse", "concentrated", "reverse", "reverse_diffuse"), pwords):
            assert digest(out.tobytes()) == prior["single_heads"][label]["output_FP32_sha256"]
        metadata["published_prefix_bill_and_all_words_reproduced"] = True
    return metadata


def saturated_tests():
    class ConstantByte:
        def __init__(self, byte):
            self.byte = byte

        def take(self, bits):
            assert bits == 8
            return self.byte

    # Native q=64e1, k=-8e1 against a zero maximum. The true weight lies below 2^-53.
    deficit = 512*BF_UNIT**2
    guard, p = 384, 180
    root = isqrt(DIMENSION << (2*guard))
    lo, hi = ticks_for_exponential(deficit, p, root, guard)
    assert 0 < lo <= hi < (1 << (p-53))
    yes, yes_bits, y = accept(deficit, 3, ConstantByte(0))
    no, no_bits, n = accept(deficit, 3, ConstantByte(255))
    assert yes and not no and (y+1) << p <= lo << (3+yes_bits)
    assert n << p >= hi << (3+no_bits)
    # An astronomically small positive probability may be rejected using a short prefix.
    huge, numbits, _ = accept(1 << 1000, 17, ConstantByte(255))
    assert not huge and numbits == 8
    return {"native_logit_difference": "-512/sqrt(128)", "tail_cap": "1/8",
            "forced_deep_accept_bits": yes_bits, "forced_reject_bits": no_bits,
            "1001_bit_deficit_reject_bits": numbits}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--rows", type=int, default=65536)
    choices = ["mixed", "peaked", "peaked_tighter_tail", "flat", "fallback"]
    parser.add_argument("--panels", nargs="+", choices=choices, default=choices)
    args = parser.parse_args()
    rows = fixture(args.rows)
    raw, image, writer = publish(rows)
    praw, pimage, pwriter = seal_checkpoints(rows, 64)
    assert raw == praw
    result = {"dimension": DIMENSION, "line_B": LINE, "fixture_seed": SEED,
              "key_only_writer": writer, "signed_prefix_writer": pwriter,
              "exponential_comparison_edges": saturated_tests(), "panels": []}
    q = queries()
    pattern = 1.0+(np.arange(DIMENSION) % 4)/4
    groups = {
        "mixed": ([q[name] for name in ("diffuse", "concentrated", "reverse", "reverse_diffuse")],
                  SEED+1000, "matched_mixed", 0),
        "peaked": ([tuple(bf_units(w) for w in as_words(scale*pattern))
                    for scale in (4096, -4096, 2048, -2048)], SEED+2000, "sharply_concentrated", 0),
        "flat": ([(0,)*DIMENSION]*4, SEED+3000, "zero_queries_flat_weights", 0),
    }
    sharp_queries, sharp_seed, _, _ = groups["peaked"]
    groups["peaked_tighter_tail"] = (sharp_queries, sharp_seed, "sharply_concentrated_tighter_tail", 12)
    for panel in args.panels:
        if panel == "fallback":
            small = fixture(259)
            sraw, simage, all_writer = publish(small, all_appends=True)
            flatraw, flatimage, _ = publish(small)
            assert flatraw == sraw and flatimage == simage
            pr, pi, _ = seal_checkpoints(small, 64)
            assert pr == sraw
            result["small_all_appends_key_only_writer"] = all_writer
            result["panels"].append(compare(small, sraw, simage, pi, [q["outside"]],
                                             SEED+4000, "mixed_sign_gate_failure"))
        else:
            qset, seed, name, tail_bits = groups[panel]
            result["panels"].append(compare(rows, raw, image, pimage, qset, seed, name, tail_bits))
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
