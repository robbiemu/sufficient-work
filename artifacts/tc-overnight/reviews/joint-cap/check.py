"""Independent rational checks for the signed entry bound. Run with Python 3.11."""
from fractions import Fraction as Q
from itertools import combinations, product

DELTA = Q(1, 100)


def determinant(m):
    a, b, c, d, e, f, g, h, i = m
    return a*(e*i - f*h) + b*(f*g - d*i) + c*(d*h - e*g)


def exclusions():
    # Multiaffinity reduces the closed perturbation boxes to their vertices.
    # For M3 the free bottom-left coefficient also ranges over [2, 3].
    minima = []
    for m in [(1, 1, 2, 1, 2, 3, 3, 3, 20), (2, 1, 1, 3, 1, 2, 5, 1, 1),
              (1, 1, 1, 1, 2, 1, 2, 1, 1), (1, 1, 1, 1, 2, 1, 3, 1, 1)]:
        sign = 1 if determinant(m) > 0 else -1
        least = min(sign * determinant([40*x + y for x, y in zip(m, eps)])
                    for eps in product((-1, 1), repeat=9))
        assert least > 0
        minima.append(Q(least, 40**3))
    print("min oriented determinants", *minima)


def allocations(p):
    # Label W by low/high. Count placements of L, H1 and H2, ignoring group IDs.
    solutions = {}
    for r in range(1, 4*p + 1):
        for h in range(1, 4*p//r + 1):
            for q in range(1, 4*p//(r*h) + 1):
                if r*h < 2*p or q < 2:
                    continue
                assert r*h == 2*p and q == 2
                cells = set(range(r*h))
                count = 0
                for low in combinations(sorted(cells), 2):
                    high = cells.difference(low)
                    if {i//h for i in low} & {i//h for i in high}:
                        continue
                    for first in combinations(sorted(high), p-1):
                        second = high.difference(first)
                        if {i % h for i in first}.isdisjoint(i % h for i in second):
                            count += 1
                if count:
                    solutions[(r, h, q)] = count
    assert solutions == {(p, 2, 2): 2*p}
    print("p", p, "splits and placements", solutions)


def error(row, words, targets):
    return sum((row[0]*x + row[1]*y - t)**2
               for (x, y), t in zip(words, targets, strict=True))


def cap(p, A, rho):
    # Store the scaled rows U/A and the scaled private columns A*v, A*W.
    eta = rho/(A*A - 200)
    first = ((Q(11, 2), Q(-5, 2)), (12, -4))
    high = ((Q(9, 2), Q(-7, 2)), (1, 1), first[0])
    low = ((Q(177, 10), Q(-63, 10)),)*2 + ((A*A - 82, A*A - 242),)
    assert max(abs(z) for col in first + high + low for z in col) <= A*A
    total1 = total2 = 0
    for c in (-1, 0, 1):
        row = ((10 + 21*eta*c)/80, (-10 + 59*eta*c)/80)
        assert max(map(abs, row)) <= 1
        total1 += error(row, first, (1, 2))
        total2 += 2*error(row, low, (3, 3, 20 + DELTA*c))
    for i in range(1, p):
        for x, y in ((1, 1), (1, 2), (2 + Q(i, p), 1)):
            row = (Q(2*x + 7*y, 16), Q(9*y - 2*x, 16))
            assert max(map(abs, row)) <= 1
            total1 += error(row, first, (x+y, 2*x + 3*y))
            total2 += 2*error(row, high, (x, y, x+y))
    assert total1/(2*p) == eta**2/(5*p)
    assert total2/(2*p) == 2*(DELTA-rho)**2/p
    if not rho or A < 20 or A*A < p:
        return
    assert 4*eta < Q(1, p) and 2*eta < Q(1, 40)
    assert total1/(4*eta**2) + total2*40**2 < 1
    lower = ((1 - 15*eta/2)/(1 + eta + 53/A**2))**2
    upper = (A**2/(A**2-200))**2
    assert 1 - 107/A**2 <= lower <= 1 <= upper <= 1 + 1200/A**2
    assert total1/(2*p) == upper*rho**2/(5*p*A**4)


if __name__ == "__main__":
    exclusions()
    for p in (2, 4, 8):
        allocations(p)
    cases = 0
    for p, A, rho in product((2, 4, 8, 64), (Q(16), Q(20), Q(41, 2), Q(10**5)),
                             (DELTA, DELTA/3, Q(1, 10**120), Q(0))):
        cap(p, A, rho)
        cases += 1
    print("exact signed constructions", cases, "including rho = 0 and 10^-120")
