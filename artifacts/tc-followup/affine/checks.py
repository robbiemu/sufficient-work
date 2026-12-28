"""Exact checks of the rounded input convention and the quarter-simplex witness."""
from functools import cache
from itertools import combinations
import json
from math import comb, inf, nextafter, sqrt
from struct import pack

from affine import F, OLD, load, read, table


def bits(v):
    return int.from_bytes(pack(">d", v), "big")


def rounded(x, v, square=False):
    """Is v the nearest binary64 value to x (or sqrt(x)), with ties to even?"""
    lo, hi = [(F(v) + F(nextafter(v, direction))) / 2 for direction in (-inf, inf)]
    if square:
        assert lo > 0
        lo, hi = lo * lo, hi * hi
    assert lo < x < hi or (x in (lo, hi) and bits(v) % 2 == 0)


def checked(panel, request, mode):
    """Confirm each exact normalized anchor and a directly testable error margin."""
    normalized, scale = table(panel, request, "normalized", mode)
    raw, den = table(panel, request, "raw", mode)
    for i, d in enumerate(request["dots"][mode]):
        n = panel[mode]["rows"][i][0]
        z = sqrt(n)
        rounded(F(n), z, square=True)
        for j, x in enumerate(d[1:]):
            p = x / z
            rounded(F(x) / F(z), p)
            assert F(p) * scale == normalized[i][j] and F(x) * den == raw[i][j]
            assert (1 << 53) * abs(F(x) - F(z) * F(p)) <= F(z) * abs(F(p))
    return normalized, scale


def quadratic(gram, w):
    return sum(F(g) * a * b for a, row in zip(w, gram, strict=True)
               for b, g in zip(w, row, strict=True))


def check_rays(gram):
    for j in range(4):
        def value(t):
            return quadratic(gram, [(1 - t) / 4 + t * (k == j) for k in range(4)])
        left, mid, right = map(value, (F(0), F(1, 2), F(1)))
        assert min(left, right) > 0
        c = 2 * (right + left - 2 * mid)
        if c > 0:
            t = (left + c - right) / (2 * c)
            if 0 < t < 1:
                assert value(t) > 0


def score(row, w):
    return sum(x * y for x, y in zip(row, w, strict=True))


def verify_tree(test, ids, tables):
    """Read the old preorder certificate. Each leaf must cover its closed cell."""
    m = test["m"]
    edges = tuple(combinations(sorted(ids[:m]), 2))
    tree = iter(test["tree"])
    assert test["status"] == "pass" and len(test["tree"]) == test["visits"]

    @cache
    def flags(w):
        vals = []
        for tab in tables:
            scores = {i: score(tab[i], w) for i in ids[:m]}
            vals.append(sum(1 << k for k, (i, j) in enumerate(edges) if scores[i] < scores[j]))
        return vals

    def visit(cell):
        mark = next(tree)
        if mark == ".":
            h, f = zip(*map(flags, cell))
            # A pair can be removed only when both modes always return the
            # same fixed ID at all four vertices, including the tie rule.
            fixed_yes = h[0] & h[1] & h[2] & h[3] & f[0] & f[1] & f[2] & f[3]
            possible_yes = h[0] | h[1] | h[2] | h[3] | f[0] | f[1] | f[2] | f[3]
            return (possible_yes ^ fixed_yes).bit_count()
        assert mark == "+"
        def length(pair):
            i, j = pair
            return sum((a - b) ** 2 for a, b in zip(cell[i], cell[j], strict=True))
        i, j = max(combinations(range(4), 2), key=length)
        midpoint = tuple((a + b) / 2 for a, b in zip(cell[i], cell[j], strict=True))
        return max(visit(cell[:k] + (midpoint,) + cell[k + 1:]) for k in (i, j))

    corners = tuple(tuple(F(3 + 4 * (i == j), 16) for j in range(4)) for i in range(4))
    upper = visit(corners)
    assert next(tree, None) is None and upper == test["upper"] <= test["limit"]
    return dict(upper=upper, leaves=test["tree"].count("."), order_pairs=flags.cache_info().currsize)


def witness():
    idx = 22
    panel, request = load(idx)
    name = panel["subject"]
    assert name == "international_law"
    ids = read(OLD / "plans/query-draws.json")["indices"][name]
    assert sorted(ids) == list(range(64))
    saved = read(OLD / "reports/simplex.json")["tasks"][idx]
    assert saved["subject"] == name
    extension, = [r for r in read(OLD / "reports/extended.json")["changes"]
                  if (r["i"], r["m"], r["key"]) == (idx, 56, "quarter")]
    assert extension["status"] == "unknown" and extension["split"]["depth"] == 44
    weights = (142, 170, 291, 153)
    w = [F(v, 756) for v in weights]
    assert sum(w) == 1 and min(w) > F(3, 16)
    tables, values, orders = [], [], []
    # For zero-sum perturbations, total variation is half the L1 distance.
    # This margin keeps every ID pair strictly ordered and all weights in range.
    radius = min(w) - F(3, 16)
    for mode in ("head", "full"):
        tab, _ = checked(panel, request, mode)
        gram = request["query_grams"][mode]["four"]
        assert quadratic(gram, w) > 0
        # Sylvester's criterion via exact symmetric elimination, for all weights.
        mat = [[F(x) + F(gram[j][i]) for j, x in enumerate(row)] for i, row in enumerate(gram)]
        while mat:
            assert mat[0][0] > 0
            mat = [[x - row[0]*mat[0][j]/mat[0][0] for j, x in enumerate(row) if j]
                   for row in mat[1:]]
        val = [score(row, w) for row in tab]
        assert len(set(val)) == 64
        for i, j in combinations(range(64), 2):
            diff = [x - y for x, y in zip(tab[i], tab[j], strict=True)]
            spread = max(diff) - min(diff)
            if spread:
                radius = min(radius, abs(val[i] - val[j]) / spread)
        tables.append(tab)
        values.append(val)
        orders.append(sorted(ids, key=lambda i: (-val[i], i)))
    assert radius > 0
    tests = {r["m"]: r for r in saved["tests"]["quarter"]}
    assert tests[56]["status"] == "unknown"
    counts = []
    h, f = values
    for m, expected in ((56, 184), (60, 208), (64, 223)):
        pairs = comb(m, 2)
        limit = max(48 * pairs // 496, pairs - 1512, 183 * pairs // 1540)
        assert tests[m]["limit"] == limit
        a, b = [[i for i in order if i in ids[:m]] for order in orders]
        rank = {v: k for k, v in enumerate(b)}
        count = sum(rank[i] > rank[j] for i, j in combinations(a, 2))
        assert expected == count == sum((h[i] - h[j]) * (f[i] - f[j]) < 0
                                         for i, j in combinations(ids[:m], 2))
        item = dict(m=m, limit=limit, discordant=count, tau=str(1 - F(2 * count, pairs)))
        if m > 56:
            item["saved_tree"] = verify_tree(tests[m], ids, tables)
        counts.append(item)
    return dict(subject=name, weights=weights, denominator=sum(weights), counts=counts,
                strict_TV_radius=str(radius), draw=ids, head=orders[0], full=orders[1])


if __name__ == "__main__":
    print(json.dumps(witness(), sort_keys=True))
