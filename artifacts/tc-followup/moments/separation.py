"""Exact finite controls for one shared bit. Only standard library imports."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def hull(points):
    """Nondominated lower chain in coordinates (D2, D1)."""
    chain = []
    for x, y in sorted(set(points)):
        if chain and (x == chain[-1][0] or y >= chain[-1][1]):
            continue
        while len(chain) >= 2:
            (a, b), (c, d) = chain[-2:]
            if (c - a) * (y - d) > (d - b) * (x - c):
                break
            chain.pop()
        chain.append((x, y))
    return chain


def value(chain, budget):
    if budget < chain[0][0]:
        return None
    for (x, y), (u, v) in zip(chain, chain[1:]):
        if budget <= u:
            return y + (v - y) * (budget - x) / (u - x)
    return chain[-1][1]


def all_books():
    alphabet = [-1, 0, 1]
    books = [(a,) for a in alphabet] + list(combinations(alphabet, 2))
    for row in product(books, repeat=3):
        if sum(map(len, row)) <= 4:
            yield row


def book_frontier(rows, books, joint):
    """Each observable class selects one randomized index from one installed book."""
    varying = next((j for j in range(3) if len(books[j]) == 2), 0)
    options = [(u * v, u * w) for u, v, w in product(*books)]
    costs = defaultdict(lambda: [[F(), F()] for _ in options])
    for (x, s, y), p in rows:
        group = (x, s, y) if joint else (x, s, y)[varying]
        for j, (f, g) in enumerate(options):
            costs[group][j][0] += p * (x * y - g) ** 2
            costs[group][j][1] += p * (x * s - f) ** 2
    out = [(F(), F())]
    for choices in costs.values():
        out = hull((x + u, y + v) for (x, y), (u, v) in product(out, choices))
    return out


def family(m, scale):
    if scale is None:
        weights = [F(comb(m, j), 2**m) for j in range(m + 1)]
        z = [F(3, 4) + F(j, 4 * m) for j in range(m + 1)]
        y = [F(1)] * len(z)
    else:
        weights = [F(1)]
        for j in range(m):
            a = [u * 2**j for u in weights] + [F()]
            b = [F()] + weights
            weights = [(u + v) / (2**j + 1) for u, v in zip(a, b)]
        z = [1 + scale * (2**j - 1) for j in range(m + 1)]
        y = z
    assert sum(weights) == 1 and min(weights) > 0
    for k in range(m + 1):
        diff = sum((-1)**j * p * z[j] ** k for j, p in enumerate(weights))
        assert (diff == 0) == (k < m)
    laws = [[], []]
    for j, p in enumerate(weights):
        parity = j % 2
        p *= F(7 - 6 * parity, 4)
        for law, flip in zip(laws, [F(1, 8), F(parity)]):
            for r in [-1, 1]:
                for s, q in [(-1, flip), (1, 1 - flip)]:
                    if q:
                        law.append(((r * z[j], s, y[j]), p * q / 2))
    assert all(sum(p for _, p in rows) == 1 for rows in laws)
    for k in range(m):
        assert len({sum(p * abs(x)**k for (x, s, _), p in rows if s < 0)
                    for rows in laws}) == 1
    return laws


def predicted(rows, no_switch):
    d1 = d2 = c = F()
    atoms = defaultdict(F)
    for (x, s, y), p in rows:
        z = abs(x)
        d1 += p * (1 - z) ** 2
        d2 += p * (1 - z * y) ** 2
        if s < 0:
            c += 4 * p * z
            atoms[1 / y] += 4 * p * z * y
    chain = [(d2, d1 + c)]
    if not no_switch:
        for gain, spend in sorted(atoms.items(), reverse=True):
            x, y = chain[-1]
            chain.append((x + spend, y - spend * gain))
        assert chain[-1][1] == d1
    return chain


def check(m, scale):
    books = list(all_books())
    assert len(books) == 108
    attaining = ((-1, 1), (1,), (1,))
    points = 0
    answers = []
    for label, rows in zip(["A", "B"], family(m, scale)):
        for joint in [True, False]:
            target = predicted(rows, label == "A" and not joint)
            # No mixing across book allocations. A convex decreasing lower
            # bound at all vertices extends to all attainable points in a book.
            for book in books:
                vertices = book_frontier(rows, book, joint)
                points += len(vertices)
                if book == attaining:
                    assert vertices == target
                for x, y in vertices:
                    bound = value(target, x)
                    assert bound is not None and y >= bound
            d2 = target[0][0]
            budget = F(1, 2) if scale is None else d2 + F(1, 8)
            answers.append(value(target, budget))
    aj, al, bj, bl = answers
    if scale is None:
        assert aj == bj == bl == (1 + F(1, m)) / 64
        assert al - bl == F(7, 16)
    else:
        assert al - aj == F(1, 8) and bj == bl == al - F(1, 8) / (1 + scale)
        assert aj < bj == bl < al
    print(f"m={m} scale={scale} laws=2 contracts=2 books={len(books)} "
          f"retained vertices={points} joint A-B={aj-bj} separate A-B={al-bl}")


def limiting_constants():
    # Evaluate the proven infinite-product cancellation formula.
    moment = [1]
    for k in range(1, 5):
        moment.append(moment[-1] * (1 + 2**k))
    centered = [sum((-1)**(k-j) * comb(k, j) * moment[j] for j in range(k+1))
                for k in range(5)]
    assert moment == [1, 3, 15, 135, 2295]
    assert centered == [1, 2, 10, 98, 1834]
    a = F(1, 16)
    d1 = centered[2] * a**2
    d2 = 4 * d1 + 4 * centered[3] * a**3 + centered[4] * a**4
    c = (1 + a * centered[1]) / 2
    aj, al, b = d1 + c - F(1, 8), d1 + c, d1 + c - F(1, 8) / (1 + a)
    assert F(7, 48) > F(1, 8) and F(1, 3) * (1 + a)**2 > F(1, 8)
    assert (d2 + F(1, 8), aj, al, b) == (
        F(13269, 32768), F(61, 128), F(77, 128), F(1053, 2176))
    print(f"infinite formula, a={a} budget={d2+F(1,8)} "
          f"A joint={aj} A separate={al} B either={b}")


if __name__ == "__main__":
    for degree in (3, 4, 7, 11):
        check(degree, None)
    for degree in (5, 8):
        check(degree, F(1, 16))
    limiting_constants()
