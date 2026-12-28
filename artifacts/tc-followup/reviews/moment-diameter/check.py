"""Independent finite support tests. All decisions use rational arithmetic."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import lcm, prod


q = F(1, 16)
signs = (-1, 1)
words = (-1, 0, 1)


def annihilator(s, spectral, narrow):
    # One more evaluation point than the predicted rank. Sample on a
    # nonuniform grid where the two square roots in the spectrum are rational.
    rank = (6 if s == 2 else 4*s-1) if spectral else 2*s - s % 2
    points = []
    columns = []
    for j in range(rank+1):
        offset = F(j, rank)**2
        t = (24141+offset)/10000 if narrow else (111+9*offset)/50
        z, h = (t-1/t)/2, (t+1/t)/2
        assert F(7, 8) <= z <= 1 and h*h == 1+z*z
        points.append(z)
        columns.append([(a, (r*z, a, z, r*z*a, r*z*z, z*z, h, z*h))
                        for r, a in product(signs, repeat=2)])
    # Direct sign averaging of every monomial. Constants and repetitions
    # among the spectral features can be dropped.
    basis = {}
    for k in range(1, s+1):
        for indices in combinations_with_replacement(range(8 if spectral else 5), k):
            row = [sum(-a*prod(v[i] for i in indices) for a, v in col)
                   for col in columns]
            for pivot, b in basis.items():
                if row[pivot]:
                    row = [x-row[pivot]*y for x, y in zip(row, b)]
            if any(row):
                pivot = next(i for i, x in enumerate(row) if x)
                basis[pivot] = [F(x, row[pivot]) for x in row]
    assert len(basis) == rank
    weights = [F(1)]*(rank+1)
    for pivot, b in reversed(basis.items()):
        weights[pivot] = 0
        weights[pivot] = -sum(a*w for a, w in zip(b, weights))
    assert sum(weights) == 0 and all(weights)
    scale = sum(map(abs, weights))
    weights = [w/scale for w in weights]
    assert all(sum(a*w for a, w in zip(b, weights)) == 0 for b in basis.values())
    return points, weights


def audit_books(rows, joint, multipliers):
    # Evaluate both squared losses directly for every possible decoded pair.
    # A support line can be minimized separately on each observation class.
    data = [(r*z, a, z, mass*(p if a < 0 else 1-p)/2)
            for z, mass, p in rows for r, a in product(signs, repeat=2)]
    assert sum(prob for x, a, z, prob in data if a < 0) == q
    assert sum(prob for x, a, z, prob in data) == 1
    scale = lcm(*(prob.denominator*z.denominator**4 for x, a, z, prob in data))
    predictions = list(product(words, repeat=2))
    groups = [defaultdict(lambda: [[0, 0] for _ in predictions]) for _ in range(3)]
    for x, a, z, prob in data:
        for i, (f, g) in enumerate(predictions):
            loss = [scale*prob*(x*a-f)**2, scale*prob*(x*z-g)**2]
            assert all(v.denominator == 1 for v in loss)
            for slot in range(3):
                c = groups[slot][(x, a, z) if joint else (x, a, z)[slot]][i]
                c[0] += int(loss[0])
                c[1] += int(loss[1])
    books = []
    for base in product(words, repeat=3):
        for slot in range(3):
            for high in words:
                if high < base[slot] or (high == base[slot] and slot):
                    continue
                other = list(base)
                other[slot] = high
                cols = [predictions.index((u*v, u*w)) for u, v, w in (base, other)]
                books.append([(group[cols[0]], group[cols[1]])
                              for group in groups[slot].values()])
    assert len(books) == 108
    d1 = sum(m*(1-z)**2 for z, m, p in rows)
    d2 = sum(m*(1-z*z)**2 for z, m, p in rows)
    answer = []
    for lam in multipliers:
        n, d = lam.as_integer_ratio()
        raw = min(sum(min(d*a+n*b, d*c+n*e) for (a, b), (c, e) in book)
                  for book in books)
        h = F(raw, d*scale)-d1-lam*d2
        assert h == 4*sum(m*z*(p*min(1, lam*z) if joint else min(p, 1-p+lam*z))
                          for z, m, p in rows)
        answer.append(h)
    return answer


def audit(s, spectral, narrow=False):
    z, w = annihilator(s, spectral, narrow)
    lam = [F(0)] + [1/u for u in reversed(z)]
    # The row space has codimension one. A minimax residual on this grid
    # equals sign(w) times the dot product since ||w||_1 = 1.
    error = max(abs(sum(a*min(u, l*u*u) for a, u in zip(w, z))) for l in lam)
    curves = [audit_books([(u, abs(a), 2*q if a*t > 0 else 0)
                           for a, u in zip(w, z)], True, lam) for t in signs]
    budgets = {0} | {(h[i]-h[i-1])/(lam[i]-lam[i-1])
                     for h in curves for i in range(1, len(h))}
    assert min(budgets) == 0
    def price(h, b):
        return max(x-l*b for x, l in zip(h, lam))
    gap = max(abs(price(curves[0], b)-price(curves[1], b)) for b in budgets)
    assert gap == 8*q*error > 0
    mass = [2*a*(1-q) if a > 0 else -2*a*q for a in w]
    b = 1-sum(m*(1-u*u)**2 for u, m in zip(z, mass))
    sep = [price(audit_books([(u, m, p) for u, m, p in zip(z, mass, probs)],
                             False, lam), b) for probs in ([q]*len(w), [int(a < 0) for a in w])]
    assert sep[1] == 0 and 4*q*min(z) <= sep[0] < 4*q
    if narrow:
        assert sep[0] > F(2499, 10000)
    print(f"s={s} mixed={spectral} nodes={len(z)} narrow={narrow} "
          f"joint={float(gap):.9g} separate={float(sep[0]):.9g}")


def audit_kernel(s):
    n = 4*s
    freq = Counter(2*(i-j)+4*n*r for i, j, r in product(range(n), range(n), signs))
    assert min(map(abs, freq)) > 8*s and len(freq) == 4*n-2
    integral = sum(F(m, n*(k*k-1)) for k, m in freq.items())
    assert integral > F(1, 72*s)
    assert 8*F(1, 1024)**(s+1) < F(1, 144*4*s)


if __name__ == "__main__":
    for order in (2, 3, 4):
        for mixed in (False, True):
            audit(order, mixed)
    audit(2, True, True)
    for order in range(2, 33):
        audit_kernel(order)
    print("All 108 installations checked per law. Kernel orders 2 through 32 passed.")
