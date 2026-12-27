"""Independent, deterministic checks for the score paths and their realization."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, fsum, lcm, log1p, sqrt
from operator import mul


def top(values, k):
    return frozenset(sorted(range(len(values)), key=values.__getitem__, reverse=True)[:k])


def allowance(n, k):
    budget, count = k * (n - k), 0
    for gap in range(1, n):
        take = min(n - gap, budget // gap)
        budget -= gap * take
        count += take
    return count


def two():
    # Every crossing of the four available lines is at 0, 1/2 or 1.
    lists = list(product([(0, 0), (0, 1), (1, 0), (-1, 1)], repeat=4))
    for k in (1, 2, 3):
        paths = [tuple(top([a * t + 4 * b for a, b in lines], k) for t in range(5))
                 for lines in lists]
        cap = allowance(4, k)
        assert all(len(set(row)) <= cap + 1 for row in paths)
        assert all(len(set(zip(a, b))) <= 2 * cap + 1 for a in paths for b in paths)
    print("two queries with repeated lines, endpoint ties and simultaneous crossings",
          len(lists) ** 2 * 3, "cases")

    # Closest k integers to t and n-1-t. All crossings occur at half integers.
    for n, k in [(4, 1), (64, 16)]:
        path = [top([2 * i * t - 4 * i * i for i in range(n)], k)
                for t in range(4 * (n - 1) + 1)]
        pairs = set(zip(path, reversed(path)))
        charge = sum(abs(sum(a) - sum(b)) for a, b in zip(path, path[1:]))
        assert (len(set(path)), len(pairs), charge) == (n - k + 1, 2 * (n - k) + 1, k * (n - k))
        print("mirrored paths", (n, k), "masks per side, pairs, charge", len(set(path)), len(pairs), charge)
    cap = allowance(64, 16)
    assert cap == 277
    print("upper bounds at (64, 16) for masks per side, pairs, measurements",
          cap + 1, 2 * cap + 1, 4 * cap + 3)


def lines_for(n, k):
    # Clear denominators and use the closed form of the tail recurrence.
    q = min(k, n - k)
    d = max(n - 2 * q, 1)
    lines = [(0, 0)]
    for j in range(1, q):
        lines.extend([(2 * d, -2 * d * (2 * j - 1)), (-d, 2 * j * d)])
    for s in range(n - 2 * q):
        lines.append((d + s, -d * (2 * q - 1) - 2 * q * s - s * (s + 1) // 2))
    floor = min(b + min(0, a * 4 * (n + 1)) for a, b in lines) - 1
    lines.append((0, floor))
    return lines if k == q else [(-a, -b) for a, b in lines]


def masks(lines, k):
    # Include all chambers and vertices of the real line, even beyond [0,L].
    n = len(lines)
    roots = sorted({Q(d - b, a - c) for (a, b), (c, d) in combinations(lines, 2) if a != c})
    samples = roots + [roots[0] - 1, roots[-1] + 1] + [(a + b) / 2 for a, b in zip(roots, roots[1:])]
    possible = set()
    for t in samples:
        values = [a * t.numerator + b * t.denominator for a, b in lines]
        cutoff = sorted(values, reverse=True)[k - 1]
        fixed = frozenset(i for i, v in enumerate(values) if v > cutoff)
        tied = [i for i, v in enumerate(values) if v == cutoff]
        possible.update(fixed.union(subset) for subset in combinations(tied, k - len(fixed)))
    # Independently select a strict witness for each mask at x/2 in (0,n+1).
    strict = {}
    for x in range(1, 2 * n + 2, 2):
        values = [a * x + 2 * b for a, b in lines]
        order = sorted(values, reverse=True)
        assert order[k - 1] > order[k]
        strict.setdefault(top(values, k), x)
    assert len(strict) == n - 1 and possible == strict.keys()
    return strict


def mm(a, b):
    columns = list(zip(*b))
    return [[sum(map(mul, row, col)) for col in columns] for row in a]


def eliminate(matrix, inverse=False):
    # Bareiss elimination. In inverse mode return an integer multiple of the
    # inverse. In symmetric mode check every leading principal minor.
    n = len(matrix)
    eye = [[int(i == j) for j in range(n)] for i in range(n)]
    rows = [row + (e if inverse else []) for row, e in zip(matrix, eye)]
    if not inverse:
        assert all(row == list(col) for row, col in zip(matrix, zip(*matrix)))
    prev = 1
    for j in range(n):
        if inverse:
            h = next(i for i in range(j, n) if rows[i][j])
            rows[j], rows[h] = rows[h], rows[j]
        p = rows[j][j]
        assert inverse or p > 0
        for i in range(0 if inverse else j + 1, n):
            if i != j:
                m = rows[i][j]
                products = [p * x - m * y for x, y in zip(rows[i], rows[j])]
                if not inverse:
                    assert all(v % prev == 0 for v in products)
                rows[i] = [v // prev for v in products]
        prev = p
    if inverse:
        result = [row[n:] for row in rows]
        assert mm(matrix, result) == [[prev * x for x in row] for row in eye]
        return prev, [row[:-1] for row in result]


def basis(n, k):
    lines = lines_for(n, k)
    strict = masks(lines, k)
    coords = [[int(i in mask) for i in range(n)] for mask in strict]
    scale, dual = eliminate(coords + [[1] * n], inverse=True)
    assert abs(scale) == min(k, n - k)
    return lines, strict, coords, dual


EPS_DEN = 2**20
EPS = 1 / EPS_DEN


def public(lines, strict, k, m, a, b):
    # t = L (m u - a) or L (m v - b). Store integer numerators before
    # dividing by the common C and scaling by EPS.
    length = 4 * (len(lines) + 1)
    p = [[s * length * z + c for z in (-a, m - a, -a)] for s, c in lines]
    q = [[s * length * z + c for z in (-b, -b, m - b)] for s, c in lines]
    d = [[y - x for x, y in zip(left, right)] for left, right in zip(p, q)]
    big = 1 + max(sum(map(abs, row)) for row in p + d)
    for (s, x), (f, y) in product(strict.items(), repeat=2):
        u, v = 2 * length * a + x, 2 * length * b + y
        w = (2 * length * m - u - v, u, v)
        assert min(w) > 0
        read = [sum(map(mul, w, row)) for row in p]
        full = [z + sum(map(mul, w, row)) for z, row in zip(read, d)]
        assert (top(read, k), top(full, k)) == (s, f)
    visible = []
    for row, delta in zip(p, d):
        x = [v / big for v in row]
        visible.append([EPS * v for v in x + [sqrt(1 - sum(t * t for t in x))]]
                       + [EPS * v / big for v in delta])
    return visible, [[EPS * v / big for v in row] for row in q]


def gram(n, k, coords, dual, bits):
    # rho = 4/5, gamma = 2^-10. Perturb all off-diagonal correlations by
    # +/- 1/(20n). Check the centered update Gram by multiplying back.
    r = n - 1
    t = [[20 * n * int(i == j) for i in range(r)] for j in range(r)]
    for z, (i, j) in enumerate(combinations(range(r), 2)):
        t[i][j] = t[j][i] = 16 * n + (1 if bits >> z & 1 else -1)
    y = mm(mm(dual, t), zip(*dual))
    factor = 2 * min(k, n - k) ** 2
    den = factor * 20 * n * 1024
    g = [[den + 2 * y[i][j] - y[i][i] - y[j][j] for j in range(n)] for i in range(n)]
    c = [[n * v - k for v in row] for row in coords]
    assert mm(mm(c, g), zip(*c)) == [[factor * n * n * x for x in row] for row in t]
    # The visible Gram has trace below 2n EPS^2 for either grid.
    scale = lcm(den, EPS_DEN**2)
    eliminate([[v * (scale // den) - (i == j) * 2 * n * (scale // EPS_DEN**2)
                for j, v in enumerate(row)] for i, row in enumerate(g)])
    return [[v / den for v in row] for row in g]


def dot(x, y):
    return fsum(map(mul, x, y))


def classifier(vec):
    # Central differences for the readout, w and the input's trainable row.
    h, u = vec[:4], vec[4:]
    p = [0.0] * 4 + [1.0] + [0.0] * len(u) + u

    def loss():
        feature = h + [dot(p[5:5 + len(u)], p[5 + len(u):])]
        return log1p(exp(dot(p[:5], feature)))

    step = 2**-16
    for j, val in enumerate(h + [0.0] + u + [0.0] * len(u)):
        old = p[j]
        p[j] = old + step
        high = loss()
        p[j] = old - step
        low = loss()
        p[j] = old
        assert abs((high - low) / (2 * step) - val / 2) < 2e-11


def realize(g, visible, dots):
    # Floating point Cholesky and gradient sanity checks, separate from the
    # exact residual and mask checks.
    n = len(g)
    queries = [[float(i in (j, j + 4)) for i in range(7 + n)] for j in range(3)]
    for query in queries:
        classifier(query)
    candidates = []
    for i, row in enumerate(visible):
        assert abs(dot(row[:4], row[:4]) / EPS**2 - 1) < 1e-14
        x = row.copy()
        for j, prev in enumerate(candidates):
            x.append((g[i][j] - dot(x, prev)) / prev[7 + j])
        x += [sqrt(1 - dot(x, x))] + [0.0] * (n - i - 1)
        candidates.append(x)
        assert all(abs(dot(x, y) - g[i][j]) < 1e-14 for j, y in enumerate(candidates))
        assert all(abs(dot(x, y) - z) < EPS * 1e-14 for y, z in zip(queries, dots[i]))
        classifier(x)


def main():
    two()
    cases = grids = grams = 0
    for n in [*range(4, 13), 64]:
        for k in range(1, n):
            lines, strict, coords, dual = basis(n, k)
            cases += 1
            if n == 64 and k not in (1, 16, 32, 48, 63):
                continue
            views = [public(lines, strict, k, *args) for args in [(1, 0, 0), (10000, 2000, 6000)]]
            grids += 2 * (n - 1) ** 2
            bits = (n - 1) * (n - 2) // 2
            for pattern in (range(1 << bits) if n <= 5 else [-1, 0]):
                g = gram(n, k, coords, dual, pattern)
                grams += 1
                if (n, k) in [(4, 1), (4, 2), (4, 3), (64, 16)]:
                    for view in views:
                        realize(g, *view)
    print("all real strata, tie choices and basis checks", cases, "cases")
    print("strict ordered pairs checked across both grids", grids)
    print("exact update and residual Gram checks", grams)
    print("classifier and public data checks passed on both grids for n=4 all k and (64,16)")


if __name__ == "__main__":
    main()
