"""Exact rational and small linear-program checks for mass-only common clocks."""
from fractions import Fraction as Q
from itertools import product
from math import log, prod


def family(n):
    return [[Q(1)] + [Q(1, n*n)]*(n-1), [Q(1,n)]*n]


def nodes(n):
    width = 1
    while width <= n:
        for left in range(0, n, width):
            yield list(range(left, left+width))
        width *= 2


def distortion(heads, rates):
    worst = 1
    for region in nodes(len(rates)):
        v = sum(rates[i] for i in region)
        for w in heads:
            c = max(w[i]/rates[i] for i in region)
            d = sum(w[i] for i in region)
            worst = max(worst, c*v/d)
    return worst


def exact_mass_bounds():
    # Concentrating all envelope slack onto a largest-probability row gives
    # the largest possible individual envelope under mass domination.
    count = 0
    cutoffs = [Q(0),Q(1,8),Q(1,4),Q(1,2),Q(3,4),Q(1)]
    for p in product(cutoffs, repeat=4):
        hit = 1-prod(1-x for x in p)
        for kappa in [Q(1),Q(6,5),Q(2),Q(3)]:
            max_envelope = max(p)+(kappa-1)*sum(p)
            assert min(1,max_envelope) <= kappa*hit
            count += 1
    return count


def ring_checks():
    count = 0
    for d in range(1,8):
        n = 2**d
        heads = family(n)
        harmonic = [Q(1, 2**(i-1).bit_length()) for i in range(1,n+1)]
        assert distortion(heads,harmonic) <= 1+Q(d,2)
        for kappa in [Q(3,2),Q(2),Q(3),Q(4),Q(d+2)]:
            frac = 1/(2*kappa)
            v = [Q(0)]*n
            remainder = Q(1)
            for j in range(d,0,-1):
                half = 2**(j-1)
                v[half:2*half] = [frac*remainder/half]*half
                remainder *= 1-frac
            v[0] = remainder
            assert sum(v)==1
            sharp_condition = all(1/(1+Q(2**j-1,n*n)) <= kappa*(1-frac)**j
                                  for j in range(d+1))
            assert (distortion(heads,v) <= kappa) == sharp_condition
            count += 1
    return count


def lp_checks():
    # A separate finite feasibility oracle sees all rows and all simultaneous
    # probability constraints. SciPy is optional for the exact rational tests.
    import numpy as np
    from scipy.optimize import linprog
    count = 0
    for n in [2,4,8,16,32]:
        h = family(n)
        for k in [Q(j,20) for j in range(21,81)]:
            rows = []
            for r in nodes(n):
                for i in r:
                    a = max(x[i]/sum(x[j] for j in r) for x in h)
                    row = np.zeros(n)
                    row[r] += float(a)
                    row[i] -= float(k)
                    rows.append(row)
            actual = linprog(np.zeros(n), A_ub=rows, b_ub=np.zeros(len(rows)),
                             A_eq=np.ones((1,n)), b_eq=[1], bounds=(0,None),
                             method="highs").success
            x = 1-1/(2*k)
            expect = all(1/(1+Q(2**j-1,n*n))<=k*x**j for j in range(n.bit_length()))
            assert actual == expect, (n,k,actual,expect)
            count += 1
    return count


if __name__ == "__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--lp", action="store_true")
    args=p.parse_args()
    print("mass cases",exact_mass_bounds())
    print("dyadic ring cases",ring_checks())
    if args.lp:
        print("independent linear feasibility cases",lp_checks())
