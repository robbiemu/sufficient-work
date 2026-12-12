"""Independent finite checks of the median proof, native output, and sampling assumptions."""
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from math import comb
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "categorical"))
import packed


def median_and_risk():
    # Count injective choices of witnesses for k ordered coordinates, including repeats.
    extremes = {}
    for k in (2, 3):
        g = 2*k - 1
        assignments = list(permutations(range(g), k))
        witness_sets = list(combinations(range(g), k))
        counts = []
        for witnesses in product(witness_sets, repeat=k):
            counts.append(sum(all(i in group for i, group in zip(choice, witnesses, strict=True))
                              for choice in assignments))
        assert min(counts) == (2 if k == 2 else 6)
        extremes[g] = {"ordered_witness_families": len(counts),
                       "minimum_distinct_assignments": min(counts), "maximum": max(counts)}

    q = 65536
    u = Fraction(1, 2**24)
    r = (Fraction(1, 20)-u)/(1+u)
    bounds = {}
    for m in (3716, 3717):
        # Consecutive differences of balanced cumulative weights give the same multiset.
        weights = [((j+1)*q)//m - (j*q)//m for j in range(m)]
        a = Fraction(sum(t*t for t in weights), q*q)
        assert sum(weights) == q and set(weights) == {17, 18}
        risk = 4*comb(5, 3)*a**3/r**6
        assert (risk < Fraction(1, 20)) == (m == 3717)
        bounds[m] = {"weights_18": weights.count(18), "sum_squared_weights": str(a),
                     "four_head_failure_bound": str(risk)}

    # All five batches copied from the first, whose draws are still iid internally.
    # One head, equal scores, exactly one row worth e1 and n-1 zero values.
    m = 3717
    n = 16*m
    min_error_on_hit = Fraction(17, q) - Fraction(1, n)
    assert min_error_on_hit**2 > Fraction(1, 400*n)
    union_lower = Fraction(m, n) - Fraction(comb(m, 2), n*n)
    assert union_lower > Fraction(605, 10000)
    return {"witness_counts": extremes, "equal_batch_boundary": bounds,
            "dependent_batches": {"rows": n, "single_head_failure_lower": str(union_lower),
                                  "error_on_hit_lower": str(min_error_on_hit)}}


def make_head(rows, q, seed):
    raw, index, _ = packed.publish(rows)
    return packed.Head(packed.Backing(raw, index), q, seed)


def actual_edge_calls():
    n = 128
    words = (0x7f7f, 0xff7f, 0x0001, 0x8001, 0x0000, 0x8000, 0x0080, 0x8080)
    single = np.zeros(1, dtype=packed.SOURCE_ROW)
    single["key"][0] = np.resize(np.asarray(words, dtype="<u2"), n)
    single["value"][0] = np.resize(np.asarray(words[::-1], dtype="<u2"), n)
    expected = [int(v) << 16 if int(v) & 0x7fff else 0 for v in single["value"][0]]
    reports = {}
    for name, q in (("n1_uniform", (0,)*n), ("n1_ranked", (2**260,)*n)):
        h = make_head(single, q, 81273)
        for count, median in ((18585, True), (32768, False)):
            h.extend(count)
            assert h.output(median).tolist() == expected
            assert h.accepted == [0]*count
        reports[name] = {"branch": h.branch, "entropy_bits_for_mean": h.entropy.used,
                         "first_eight_words": [f"{w:08x}" for w in expected[:8]]}

    two = np.zeros(2, dtype=packed.SOURCE_ROW)
    two["key"][1, 0] = 0xbf80
    two["value"][1, ::2] = 0x8000
    q = (2048*2**133, *((0,)*(n-1)))
    for name in ("zero_RMS", "tiny_positive_RMS"):
        if name == "tiny_positive_RMS":
            two["value"][1, :2] = (0x0001, 0x8001)
        h = make_head(two, q, 81345)
        for count, median in ((18585, True), (32768, False)):
            h.extend(count)
            assert not any(h.output(median))
        assert 1 not in h.accepted and any(t[1] == 1 for t in h.trace)
        reports[name] = {"proposals_for_mean": len(h.trace),
                         "tail_proposals": sum(t[1] == 1 for t in h.trace), "tail_hits": 0}
    return reports


def tape_with_words():
    # Flat physical rows: three low-order tape bits give one exact zero-query ticket.
    rows = np.zeros(8, dtype=packed.SOURCE_ROW)
    rows["value"][:, 3] = 0x7f7f
    rows["value"][:, 4] = 0xff7f
    rows["value"][1, :3] = (0x7f7f, 0xff7f, 0xff7f)
    rows["value"][2, :3] = (0xff7f, 0x7f7f, 0x7f7f)
    rows["value"][3, :2] = (0x0001, 0x8001)
    rows["value"][4, :2] = (0x8001, 0x0001)
    rows["value"][3, 5:9] = (0x3b80, 0x3c40, 0xbb80, 0xbc40)
    rows["value"][4, 5:9] = (0xbb80, 0xbc40, 0x3b80, 0x3c40)
    rows["value"][5, 5:9] = (0x4000, 0x4000, 0xc000, 0xc000)
    m, den = 3717, 65536
    split = den % m
    # Exactly half of the total integer weight is on source 5 with value +/-2.
    high = next(j for j in range(3, split-3) if (32768-18*j) % 17 == 0
                and 0 <= (32768-18*j)//17 <= m-split-1)
    low = (32768-18*high)//17
    block = [1, 2, 3] + [5]*high + [0]*(split-3-high)
    block += [4] + [5]*low + [0]*(m-split-1-low)
    ids = block*5
    tape = bytearray((len(ids)*3 + 7)//8 + 128)
    for j, ticket in enumerate(ids):
        pos, bit = divmod(3*j, 8)
        tape[pos] |= (ticket << bit) & 255
        tape[pos+1] |= (ticket << bit) >> 8

    class ForcedBlocks:
        used = 0

        def getrandbits(self, width):
            assert width == 1024
            start = self.used
            self.used += 128
            return int.from_bytes(tape[start:self.used], "little")

    head = make_head(rows, (0,)*128, 9287)
    head.entropy.rng = ForcedBlocks()
    head.extend(len(ids))
    assert head.accepted == ids
    expected = [1, 0x80000001, 0, 0x7f7f0000, 0xff7f0000,
                0x3f800000, 0x3f800002, 0xbf800000, 0xbf800002]
    assert head.output(True).tolist() == expected + [0]*119
    return {"draws": len(ids), "entropy_bits": head.entropy.used,
            "first_nine_FP32_words": [f"{w:08x}" for w in expected]}


if __name__ == "__main__":
    print(json.dumps({"lemma": median_and_risk(), "native_edges": actual_edge_calls(),
                      "native_cancellation_and_ties": tape_with_words()}, indent=2, sort_keys=True))
