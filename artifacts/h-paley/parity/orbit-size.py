"""Check the level-two identity and orbit bookkeeping of extension-fields.md."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import lcm, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint-search"))
from frames import phi2
from separated import check


def j(x):
    return Fraction(256*(x*x-x+1)**3, (x*x-x)**2)


def pairs(x):
    return (x, 1), (1-x, 1), (x, x-1)


def test():
    for x, y in product(range(2, 21), repeat=2):
        lhs = phi2(j(x), j(y))*(x*(1-x)*y*(1-y))**6
        rhs = 4096*prod((a-b)**2*(c-d)**2 - 16*a*b*c*d
                        for (a, b), (c, d) in product(pairs(x), pairs(y)))
        check(lhs == rhs, "degree-two polynomial")
    degrees = (5, 7, 9, 11, 13)
    R = prod(degrees)
    periods = [R//n for n in degrees]
    check(all(lcm(a, b) == R for a, b in combinations(periods, 2)), "projections")
    e = [m*pow(m, -1, n) for m, n in zip(periods, degrees)]
    powers = {sum(a*i for a, i in zip(e, z)) % R for z in product(range(4), repeat=5)}
    check(len(powers) == 1024, "edges")
    for m in periods:
        counts = Counter(v % m for v in powers)
        check(len(counts) == 256 and set(counts.values()) == {4}, "degrees")
    for a, b in combinations(combinations(range(8), 4), 2):
        check(min(a+b) < 4, "a fixed mark")
    print("Phi_2", 19**2, "orbit", R, "periods", periods, "edges", len(powers))


if __name__ == "__main__":
    test()
