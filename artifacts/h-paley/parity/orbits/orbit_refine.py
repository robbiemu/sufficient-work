"""Signed multiplicity, generic triples and small examples for orbit_check.py."""
from collections import Counter
from itertools import combinations, product

from orbit_check import EXCHANGES, KLEIN, POINTS, span, tournament, transport


def root_signs(a, p):
    f, b, d, c, z = map(p.index, POINTS)
    m = a[f][b]*a[f][d]*a[b][d]
    return tuple(m*a[f][i]*a[f][z]*a[i][z] for i in (b, d, c))


def families():
    def coset(g):
        return [tuple(h[i] for i in g) for h in KLEIN]
    yield "generic", KLEIN, 2
    for exchange in EXCHANGES:
        yield "two_classes", KLEIN + coset(exchange), 2
    for g in [(1, 0, 2, 3, 4), (2, 1, 0, 3, 4), (3, 1, 2, 0, 4)]:
        yield "harmonic", KLEIN + coset(g), 2
    yield "equianharmonic", KLEIN + coset((1, 2, 0, 3, 4)) + coset((2, 0, 1, 3, 4)), 3


def check():
    maxima = Counter()
    total = possible = 0
    for signs in product((1, -1), repeat=5):
        a = tournament(*signs)
        for family, maps, bound in families():
            images = [transport(a, p) for p in maps]
            if None in images:
                continue
            counts = Counter(root_signs(a, p) for p in maps)
            maxima[family] = max(maxima[family], max(counts.values()))
            if maxima[family] > bound:
                raise ValueError("signed multiplicity")
            if family != "two_classes":
                continue
            for first, *rest in combinations(images, 3):
                total += 1
                rows = [[u-v for u, v in zip(x, y)] for image in rest
                        for x, y in zip(first, image)]
                basis = span(rows)
                if 5 in basis or len(span(rows + first[:4])) == len(basis):
                    continue
                possible += 1
                for row in first[1:]:
                    if all(len(span(rows + [[u+s*v for u, v in zip(row, first[0])]]))
                           > len(basis) for s in (1, -1)):
                        raise ValueError("distinct absolute moments possible")
    print("signed", sorted(maxima.items()))
    print("generic triples, possible nonzero", total, possible)


if __name__ == "__main__":
    check()
