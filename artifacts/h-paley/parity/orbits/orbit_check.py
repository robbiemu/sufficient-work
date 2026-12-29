"""Four extensions from two inequivalent deletions. All arithmetic is integral."""
from itertools import combinations, product
from math import prod

POINTS = range(5)  # infinity, 0, 1, c, z
KLEIN = [(0, 1, 2, 3, 4), (1, 0, 3, 2, 4),
         (2, 3, 0, 1, 4), (3, 2, 1, 0, 4)]
EXCHANGES = [(1, 2, 0, 4, 3), (2, 0, 1, 4, 3)]


def tournament(x, y, u, v, t):
    upper = [[0, 1, 1, 1, 1], [0, 0, 1, x, u], [0, 0, 0, y, v],
             [0, 0, 0, 0, t], [0, 0, 0, 0, 0]]
    return [[upper[i][j] - upper[j][i] for j in POINTS] for i in POINTS]


def transport(a, p):
    # Permutation p takes each source index to its target index.
    f, b, d, c, z = map(p.index, POINTS)
    det = a[f][b] * a[f][d] * a[b][d]
    signs = [1 if i == f else det * a[f][i] for i in POINTS]
    if any(a[p[i]][p[j]] != det * signs[i] * signs[j] * a[i][j]
           for i, j in combinations((f, b, d, c), 2)):
        return None
    # Use variables W_0,...,W_4,1. The five rows are affine forms.
    out = [None] * 5
    for i in POINTS:
        correction = -sum(prod(a[k][j] for k in POINTS if k not in (i, j))
                          for j in POINTS if j != i)
        row = [0] * 6
        row[i] = prod(signs) * signs[i]
        row[5] = row[i] * (det - 1) * correction
        out[p[i]] = row
    return out


def span(rows):
    # Integer row elimination. Last coordinate is the constant term.
    pivots = {}
    for row in rows:
        for k in range(6):
            x = row[k]
            if not x:
                continue
            if k not in pivots:
                pivots[k] = row
                break
            pivot = pivots[k]
            row = [pivot[k]*u - x*v for u, v in zip(row, pivot)]
    return pivots


def check():
    compatible = tested = consistent = 0
    for signs in product((1, -1), repeat=5):
        a = tournament(*signs)
        for exchange in EXCHANGES:
            if transport(a, exchange) is None:
                continue
            compatible += 1
            maps = KLEIN + [tuple(h[i] for i in exchange) for h in KLEIN]
            images = [transport(a, p) for p in maps]
            if any(image is None for image in images):
                raise ValueError("missing Klein transformation")
            for first, *rest in combinations(images, 4):
                tested += 1
                rows = [[u-v for u, v in zip(x, y)] for image in rest
                        for x, y in zip(first, image)]
                basis = span(rows)
                if 5 in basis:
                    continue
                consistent += 1
                if len(span(rows + first[:4])) != len(basis):
                    raise ValueError("possible nonzero moving moment")
    print("compatible, tested, consistent", compatible, tested, consistent)


if __name__ == "__main__":
    check()
