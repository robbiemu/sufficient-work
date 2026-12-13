"""Independent arithmetic and complete-tape checks for KVReads.Li.Replay.

Only the standard library is needed. The membership test scans every row
using exact rational bounds and a separate high-precision exponential.
It does not use the index or a gap sampler. All FP32 reference words are checked against their
finite neighbors as exact rationals.
"""

import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt, prod
import json
import struct
import sys


def coefficient(delta, precision):
    """Exact rational evaluation of the manuscript's directed polynomial."""
    if not delta:
        return 1 << precision
    r = (2 * precision).bit_length()
    f = precision + r + 3
    square = (F(delta) * 2**(precision + 3))**2 / 128
    j = isqrt(square.numerator // square.denominator)
    j += j * j < square
    if j > 2**f:
        return 0
    total = term = F(1)
    for i in range(1, (f | 1) + 1):
        term *= F(-j, i * 2**f)
        total += term
    result = int(total * 2**f)
    for _ in range(r):
        result = result * result >> f
    return result >> (r + 3)


def fp32(x):
    """Find the nearest finite magnitude by exact distances. Canonicalize zero."""
    x = F(x)
    target = abs(x)
    largest = 0x7f7fffff

    def value(code):
        # Every binary32 magnitude is represented exactly by Python's binary64.
        return F(struct.unpack(">f", struct.pack(">I", code))[0])

    def distance(code):
        return abs(value(code) - target), code & 1

    lo, hi = 0, largest
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if value(mid) <= target:
            lo = mid
        else:
            hi = mid
    code = min((lo, hi), key=distance)
    for neighbor in (code - 1, code + 1):
        if 0 <= neighbor <= largest:
            assert distance(code) < distance(neighbor)
    return code | (0x80000000 if x < 0 and code else 0)


def check_midpoints():
    half = F(1, 2**150)
    for n, expected in [(0, 0), (1, 0), (-1, 0), (3, 2), (-3, 0x80000002)]:
        assert fp32(n * half) == expected


def joint_law():
    """Compare exact joint laws on four flat rows, with window row 2."""
    m = 4
    scale = 2**(m.bit_length() + 24)
    levels = (F(3, 2), F(2), F(4))
    # The block upper endpoint includes two outward units even at the maximum.
    cap = F(ceil((scale + 2) / levels[0]), scale)
    assert cap == F(89478487, 134217728)

    # A full-tape row passes 0, 1, 2 or 3 tests at these probabilities.
    weights = (F(1, 3), F(1, 6), F(1, 4), F(1, 4))
    pool = (0, 1, 3)
    dense = {tuple(tuple(i for i, count in zip(pool, counts) if count > h)
                   for h in range(3)): prod(weights[count] for count in counts)
             for counts in product(range(4), repeat=3)}

    # Local cells are cut by the three conditional thresholds given a proposal.
    ends = sorted([F(0), F(1), *(1 / (cap * t) for t in levels)])
    cells = [(hi, hi - lo) for lo, hi in zip(ends, ends[1:])]
    sparse = defaultdict(F)
    for proposed in product((False, True), repeat=m):
        probability, start = F(1), 0
        for i in range(m):
            if proposed[i]:
                probability *= (1 - cap)**(i - start) * cap
                start = i + 1
        probability *= (1 - cap)**(m - start)
        choices = [cells if flag else [(None, F(1))] for flag in proposed]
        for rows in product(*choices):
            reply = tuple(tuple(i for i in pool if proposed[i] and rows[i][0] * cap * t <= 1)
                          for t in levels)
            sparse[reply] += probability * prod(mass for _, mass in rows)
    assert sum(dense.values()) == 1 and len(dense) == 64 and dense == sparse


def hit(delta, mark, threshold):
    """Decide every fixture comparison without calling a transcendental function."""
    # 11 < sqrt(128) < 12. Apply exp(x) >= 1+x at x and -x.
    lower = max(0, 1 - F(delta, 11))
    # For the distant block also use exp(1) > 2.
    upper = min(1 / (1 + F(delta, 12)), F(1, 2**(delta // 12)))
    if mark * threshold <= lower:
        return True
    assert mark * threshold > upper, "rational bounds did not decide the comparison"
    return False


def decimal(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def compare(lines, expected):
    if len(lines) != len(expected):
        raise SystemExit(f"expected {len(expected)} receipt lines, found {len(lines)}")
    for line, reference in zip(lines, expected):
        fields = line.strip().split("|")
        if len(fields) != len(reference):
            raise SystemExit(f"invalid receipt line {line!r}")
        receipt = (fields[0], fields[1], int(fields[2]), F(fields[3]),
                   *(json.loads(s) for s in fields[4:]))
        if receipt != reference:
            if fields[1] == "test" and receipt[:-1] == reference[:-1]:
                words = receipt[-1]
                if len(words) != 128:
                    raise SystemExit("expected 128 FP32 words")
                for j, (word, want) in enumerate(zip(words, reference[-1])):
                    if word != want:
                        raise SystemExit(f"{fields[:3]} coordinate {j}, got {word:#010x}, "
                                         f"expected {want:#010x}")
            raise SystemExit(f"{fields[:3]} receipt differs from complete scan")
    print("Matched six block receipts, seven thresholds and lists, and 896 FP32 words.")


def fixture(name, verbose):
    """Return a complete scan in replay order. Each test has a unique peak per block."""
    keys = [-1, 1, 0, 1, -1, 0]
    values = [-1, 3, 4, 2, 1, -2]
    if name == "shifted":
        heads, window = [1], set()
    else:
        heads, window = [1, 1, -1], {1}
    block_size = 3
    p = len(keys).bit_length() + 24
    T = 2**p
    k = len(heads) * 2**18
    dots = [[q * x for x in keys] for q in heads]
    if name == "shifted":
        # The other 127 key entries are constant within each block, and q is all ones.
        dots = [[x + (-127 if i < 3 else 127) for i, x in enumerate(keys)]]
    deltas = [[max(row) - x for x in row] for row in dots]
    lower = [[F(coefficient(d, p), T) for d in row] for row in deltas]
    upper = [[max(row[j:j + 3]) + F(2, T) for j in (0, 3)] for row in lower]
    weights = [[(-Decimal(d) / Decimal(128).sqrt()).exp() for d in row]
               for row in deltas]
    for endpoints, exact in zip(lower, weights):
        for a, w in zip(endpoints, exact):
            assert decimal(a) <= w <= decimal(a + F(2, T))
    grid = [F(4), F(2), F(2)] if name == "supplied" else [sum(row) / k for row in upper]
    caps = [min(1, F(ceil(T * max(row[j] / t for row, t in zip(upper, grid))), T))
            for j in (0, 1)]
    if verbose:
        print(name, "thresholds", grid, "caps", caps)
    if name == "paid":
        assert caps == [1, 1]
        tape = [F(1, 4)] * 3 + [F(7, 8), F(3, 8), F(3, 8)]
    elif name == "shifted":
        assert caps == [F(1, 256), 1] and F(1, 16) < (1 - caps[0])**3
        tape = [F(3, 4)] * 3 + [F(7, 8), F(3, 8), F(3, 8)]
    else:
        # 1/16 skips block zero. 3/4 and 3/8 select rows 3 and 5.
        q = 1 - caps[1]
        assert F(1, 16) < (1 - caps[0])**3 and q*q < F(3, 8) < q < F(3, 4)
        tape = [F(3, 4)] * 3 + [caps[1] * F(7, 8), F(3, 4), caps[1] * F(3, 8)]
    e = max(max(t.numerator.bit_length(), t.denominator.bit_length()) for t in grid)
    width = 4096 * (1024 + len(keys).bit_length() + len(caps).bit_length()
                    + block_size.bit_length() + len(heads) + (e if name == "supplied" else 0))
    for block, cap in enumerate(caps):
        start = block_size * block
        winners = [min(range(block_size), key=lambda i: row[start + i]) for row in deltas]
        proposals = [i for i in range(block_size) if tape[start + i] <= cap]
        # Precision attempt zero only. All six observations succeed.
        fee = 2048 * (len(heads) + 1) * (width + 12 * block_size.bit_length() + len(heads) + 29)**10
        fee *= 1 + block_size * len(proposals)
        yield name, "block", block, cap, winners, proposals, fee
    for h, t in enumerate(grid):
        margin = [w - decimal(mark * t) for w, mark in zip(weights[h], tape)]
        assert min(map(abs, margin)) > Decimal("1e-7")
        flags = [hit(d, mark, t) for d, mark in zip(deltas[h], tape)]
        assert flags == [m >= 0 for m in margin]
        ids = [i for i, selected in enumerate(flags) if i not in window and selected]
        coeff = [a if i in window else max(a, t) if i in ids else F(0)
                 for i, a in enumerate(lower[h])]
        ratio = sum(a * v for a, v in zip(coeff, values)) / sum(coeff)
        words = [fp32(ratio), fp32(-ratio)] * 64
        # All coordinates alternate sign, so the Euclidean and RMS factors cancel.
        x = Decimal.from_float(struct.unpack(">f", struct.pack(">I", words[0]))[0])
        mass = sum(weights[h])
        mean = sum(w * v for w, v in zip(weights[h], values)) / mass
        rms = (sum(w * v*v for w, v in zip(weights[h], values)) / mass).sqrt()
        if name != "supplied":
            assert abs(x - mean) <= rms / 20  # Only a check on these particular tapes.
        if verbose:
            print(h, ids, ratio, f"{words[0]:#010x}", f"{words[1]:#010x}",
                  "error/RMS", f"{abs(x-mean)/rms:.8g}")
        yield name, "test", h, t, ids, words


def check(verify):
    check_midpoints()
    joint_law()
    print("Matched all 64 joint list probabilities on the four-row control.")
    with localcontext() as ctx:
        ctx.prec = 160
        expected = [row for case in ("paid", "supplied", "shifted")
                    for row in fixture(case, not verify)]
    if verify:
        compare(sys.stdin.readlines(), expected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="read the Lean --emit output")
    check(parser.parse_args().check)
