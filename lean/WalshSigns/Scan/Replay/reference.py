"""Check Lean scan fixtures by trial division, bit sums and direct integer dots."""

from argparse import ArgumentParser
from difflib import unified_diff
import sys


A = ((1, -1, 1), (-1, -1, 1), (1, -1, 1))
U = ((1, 0, -1), (0, -1, 1))
V = ((-3, 2, 1), (2, 1, 3))
SIGNS = (1, -1, 1)


def prime(p):
    return p >= 2 and all(p % i for i in range(2, p))


def direct(m, blocks, k):
    # Sum over the original three coordinates, with no zero padding or packing.
    def entry(i, orientation, row):
        values = [SIGNS[j] * (U[i][j] + orientation * V[i][j] * row[j])
                  for j in range(3)]
        return sum(sum(values[j] for j in block)**k for block in blocks)

    return [[entry(i, orientation, row) for row in A]
            for i in range(m) for orientation in (1, -1)]


def fixtures():
    primes = [p for p in range(30) if prime(p)]
    yield "prime-flags", [int(p >= 2 and not prime(p)) for p in range(26)]
    yield "primes", primes
    yield "prefix", primes[:3]
    yield "thresholds", [min(p for p in primes if p >= s) for s in (1, 2, 4, 11, 25)]
    yield "heights", [(d - 1).bit_length() for d in range(1, 6)]
    yield "padded", [1, 2, 3, 0]
    yield "labels", [[i, bit] for i in range(2) for bit in (1, 0)]
    digits = [[(j >> b) & 1 for b in range(3)] for j in range(8)]
    yield "slots", [[1 - bit for bit in bits] for bits in digits]
    yield "bins", [[sum(bit * t**b for b, bit in enumerate(bits)) % 5
                    for bits in digits] for t in range(5)]
    w = (2, -3, 5)
    for name, rows in (("forward", A), ("transpose", zip(*A))):
        yield name, [sum(x * y for x, y in zip(row, w)) for row in rows]

    for name, k, blocks in (("root", 1, [[0, 1, 2]]),
                            ("singletons", 2, [[0], [1], [2]]),
                            ("pairs", 3, [[0, 1], [2]]),
                            ("empty", 2, [])):
        for axis, m in (("bank", 1), ("matrix", 2), ("circuit", 1)):
            yield f"{name}/{axis}", direct(m, blocks, k)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare Lean output on stdin")
    expected = [f"{name}\t{values}" for name, values in fixtures()]
    if parser.parse_args().check:
        actual = sys.stdin.read().splitlines()
        if actual != expected:
            diff = unified_diff(expected, actual, "Python", "Lean", lineterm="")
            sys.exit("\n".join(diff))
        print(f"All {len(expected)} Lean output lines agree with the direct integer replay.")
    else:
        print("\n".join(expected))
