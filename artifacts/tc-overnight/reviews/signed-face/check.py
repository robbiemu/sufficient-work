"""Independent exact product tests for signed-forest.md, Python 3.11."""

from fractions import Fraction as Q
from itertools import product


def basis(d):
    return tuple(tuple(int(i == j) for i in range(d)) for j in range(d))


def mul(a, v):
    return tuple(a * x for x in v)


def add(u, v):
    return tuple(x + y for x, y in zip(u, v, strict=True))


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def decode(U, c):
    return add(mul(c[0], U[0]), mul(c[1], U[1]))


def source(rows, bits):
    """Each row is (mass, first targets, second targets). Width k is two."""
    assert sum(row[0] for row in rows) == 1
    fields = [sorted(set().union(*(row[t] for row in rows))) for t in (1, 2)]
    assert not set(fields[0]).intersection(fields[1])
    assert sum((len(f) - 1).bit_length() for f in [rows, *fields]) == bits
    first = dict(zip(fields[0], range(1, len(fields[0]) + 1)))
    second = {c: 1 if j == 1 else j+1 for j, c in enumerate(fields[1], 1)}
    # All large rows in these tests are distinct classes. Build components
    # directly and reject a second edge to a component at the same row.
    owner = {c: {c} for c in first.keys() | second.keys()}
    large = [a.keys() | b.keys() for _, a, b in rows if len(a) + len(b) > 2]
    for neighbors in large:
        merged = set()
        for c in neighbors:
            assert not merged.intersection(owner[c])
            merged.update(owner[c])
        for c in merged:
            owner[c] = merged
    lookup = {}
    for i, (mass, a, b) in enumerate(rows):
        assert mass > 0 and a and b
        if len(a) + len(b) == 2:
            assert owner[next(iter(a))].isdisjoint(owner[next(iter(b))])
        for j, l in product(a, b):
            s, t = first[j], second[l]
            X = mul(Q(1, s), a[j]), mul(Q(1, t), b[l])
            assert lookup.setdefault(X, i) == i
            assert decode(X, (s, 0)) == a[j] and decode(X, (0, t)) == b[l]


def grams(row, diagonals):
    for targets, diag in zip(row[1:], diagonals, strict=True):
        for i, j in product(range(len(diag)), repeat=2):
            entry = row[0] * sum(z[i]*z[j] for z in targets.values()) / len(targets)
            assert entry == (diag[i] if i == j else 0)


def losses(rows, shared, words):
    result = [0, 0]
    for (mass, a, b), U in zip(rows, shared, strict=True):
        for t, targets in enumerate((a, b)):
            for c, target in targets.items():
                error = add(target, mul(-1, decode(U, words[c])))
                result[t] += mass * dot(error, error) / len(targets)
    return tuple(result)


ORIGINAL = (Q(1),)
INTEGERS = (Q(1), Q(2), Q(3))
REFLECTED = (Q(13, 9), Q(26, 9), Q(17, 9))


def segments(rays, *, slopes=INTEGERS, skip=None, delta=0):
    """Copy one or two classes, sharing their first anchor f."""
    e0, e1, e2 = basis(3)
    count = len(slopes)
    original = slopes == ORIGINAL
    anchor, b = (2, Q(1, 2)) if original else (6, Q(1))
    rows, shared, words = [], [], {"f": (anchor, 0)}
    scale = Q(1, 2 * len(rays))
    expected = [0, 0]
    for i, (x, y) in enumerate(rays):
        w = (0, x, y)
        n = dot(w, w)
        p = Q(x*x, n)
        a = {"f": mul(anchor, e0)}
        if original:
            a["g"] = e2
            words["g"] = (0, Q(y, n))
        indices = [j for j in range(-count, count + 1) if j]
        for j in indices:
            a[f"a{i}_{j}"] = (0, 1, (1 if j > 0 else -1) * slopes[abs(j)-1])
        rows.append((scale, a, {f"b{i}": mul(b, e1)}))
        shared.append((e0, w))
        words[f"b{i}"] = (0, b * x / n)
        if original:
            grams(rows[-1], (mul(Q(1, 8), (4, 2, 3)), (0, Q(1, 8), 0)))
            d1, d2 = (2 + p) / 8, (1 - p) / 8
            assert d1 + d2 == Q(3, 8)
        else:
            grams(rows[-1], (mul(scale / 7, (36, 6, 28)), (0, scale, 0)))
            d1, d2 = (6 + 22*p) / 14, (1 - p) / 2
            assert d1 + Q(22, 7) * d2 == 2
        for j in indices:
            c, h = f"a{i}_{j}", f"h{i}_{j}"
            coefficient = Q(dot(a[c], w), n)
            if j != skip:
                if not coefficient:
                    assert delta > 0
                    coefficient = delta
                    d1 += Q(n, 2 * len(a)) * delta**2
                rows.append((scale / (len(indices) - int(skip is not None)), {c: e0}, {h: e1}))
                shared.append((e1, mul(1 / coefficient, e0)))
                words[h] = (1, 0)
            words[c] = (0, coefficient)
        expected[0] += d1 / len(rays)
        expected[1] += d2 / len(rays)
    bits = 6 if original else 9
    if skip is not None and original:
        bits = 4
    if len(rays) == 2:
        bits = 12
    source(rows, bits)
    assert losses(rows, shared, words) == tuple(expected)
    return tuple(expected)


def check_segments():
    for slopes, expected in (
        (ORIGINAL, {Q(1, 16)}),
        (INTEGERS, {Q(1, 20), Q(1, 10), Q(1, 4)}),
        (REFLECTED, {Q(81, 1514), Q(81, 740), Q(81, 500)}),
    ):
        levels = {}
        for index, a in enumerate(slopes, 1):
            for sign in (-1, 1):
                ray = [(a.numerator, sign * a.denominator)]
                j = -sign * index
                exact = segments(ray, slopes=slopes, skip=j)
                levels.setdefault(exact[1], set()).add(j)
                for delta in (Q(1, 5), Q(1, 37)):
                    trial = segments(ray, slopes=slopes, delta=delta)
                    assert trial[0] > exact[0] and trial[1] == exact[1]
        for ray in ((0, 1), (1, 0), (4, 1), (1, -4)):
            segments([ray], slopes=slopes)
        assert levels.keys() == expected and all(len(v) == 2 for v in levels.values())
        print("paired obstructions at second budgets", *sorted(levels))
    pair = segments([(3, 4), (4, 3)])
    assert pair == (Q(17, 14), Q(1, 4))
    print("two varying classes sharing f attain", *pair)


def cascade(x, y, z, *, require_c, require_b=False, delta=0):
    """Variable first class and constant-trace second class sharing a-."""
    e0, e1, e2, e3 = basis(4)
    left = {"f": mul(3, e0), "+": add(e1, e3), "-": add(e1, mul(-1, e3)),
            "b": mul(2, e1), "j": mul(2, e2), "l": e2, "r": e3, "s": e3}
    right = {"-": e1, "c": e1, "d": e2, "g": e2, "F": mul(2, e0)}
    rows = [(Q(1, 2), left, {"p": e2, "q": e3, "t": e3}),
            (Q(1, 4), right, {"h": e0})]
    grams(rows[0], (mul(Q(1, 16), (9, 6, 5, 4)), mul(Q(1, 6), (0, 0, 1, 2))))
    grams(rows[1], (mul(Q(1, 20), (4, 2, 2, 0)), (Q(1, 4), 0, 0, 0)))
    w = (0, x, y, z)
    n = dot(w, w)
    u = Q(y*y + 2*z*z, n)
    assert n*(u-1) == (z-x)*(z+x)
    words = {c: (v[0], Q(dot(v, w), n)) for c, v in (left | rows[0][2]).items()}
    small = ["+"] + ["c"] * require_c + ["b"] * require_b
    extra = Q(0)
    for c in small:
        name = "-" if c == "c" else c
        if not words[name][1]:
            assert delta > 0
            words[name] = (0, delta)
            extra += n * delta**2 / 16
    coeff = words["-"][1]
    words.update({"F": (2, 0), "h": (1, 0), "c": (0, coeff)})
    words["d"] = words["g"] = (0, int(not coeff))
    shared = [(e0, w), (e0, mul(1 / coeff, e1) if coeff else e2)]
    for c in small:
        h = "h" + c
        rows.append((Q(1, 4 * len(small)), {c: e0}, {h: e1}))
        shared.append((e1, mul(1 / words[c][1], e0)))
        words[h] = (1, 0)
    source(rows, 10 if len(small) == 3 else 9)
    d1, d2 = losses(rows, shared, words)
    assert (d1, d2) == ((9 + u)/16 + Q(1, 10) + extra, (3 - u)/6)
    assert d1 + Q(3, 8)*d2 == Q(17, 20) + extra
    return d1, d2


def check_cascade():
    tested = 0
    # Enumerate the actual zero statuses on the two price planes. For the
    # second plane its direction is a*e1 + b*e2, so '-' and 'c' agree.
    left = {"+": (1, 0, 1), "-": (1, 0, -1), "b": (2, 0, 0)}
    right = {"-": (1, 0), "c": (1, 0)}
    supports = [{j for j, f in right.items() if dot(f, w)}
                for w in product((-1, 0, 1), repeat=2) if any(w)]
    for x, y, z in product(range(-3, 4), repeat=3):
        if not (x or y or z):
            continue
        n = x*x + y*y + z*z
        u = Q(y*y + 2*z*z, n)
        active = {j for j, f in left.items() if dot(f, (x, y, z))}
        for c, endpoint in product((False, True), repeat=2):
            needed = {"+"} | ({"c"} if c else set()) | ({"b"} if endpoint else set())
            possible = any(("-" in active) == ("-" in s) and needed <= active | s
                           for s in supports)
            assert possible == bool((x+z) and (not c or x-z) and (not endpoint or x))
            if (u == 1 and c) or (u == 2 and endpoint):
                assert not possible
            tested += 1
    assert cascade(1, 2, 1, require_c=False) == (Q(29, 40), Q(1, 3))
    assert cascade(0, 0, 1, require_c=True) == (Q(63, 80), Q(1, 6))
    for ray in ((1, 0, 0), (3, 2, 1), (2, 0, 3)):
        cascade(*ray, require_c=True, require_b=True)
    for delta in (Q(1, 7), Q(1, 97)):
        cascade(1, 2, 1, require_c=True, delta=delta)
        for ray in ((1, 2, 1), (1, 2, -1), (0, 1, 0), (0, 0, 1)):
            cascade(*ray, require_c=True, require_b=True, delta=delta)
    print(tested, "direction and requirement tests, exact branch and endpoint repairs")


def check_avoidance():
    # Shift diag(0,1,2,2) by 1. This rank-three form has a null coordinate.
    x = (5, 13, 3, 4)
    assert -x[0]**2 + x[2]**2 + x[3]**2 == 0
    forbidden = [v for v in product((-1, 0, 1), repeat=4) if any(v)]
    assert all(dot(x, v) for v in forbidden)
    print("rank-three shifted form avoids", len(forbidden), "nonzero signed tests")
    # Avoid all e_i +/- e_(d+i) in dimension 2d by cyclic pairing.
    for d in range(2, 6):
        e = basis(2*d)
        bad = [add(e[i], mul(s, e[d+i])) for s in (-1, 1) for i in range(d)]
        for t in (Q(0), Q(1, 3), Q(1), Q(4)):
            frame = [add(e[i], mul(t, e[d+(i+1) % d])) for i in range(d)]
            assert all(any(dot(v, col) for col in frame) for v in bad)
            for i, j in product(range(d), repeat=2):
                assert dot(frame[i], frame[j]) == (1+t*t if i == j else 0)
            trace = sum(sum(i*z*z for i, z in enumerate(col)) / dot(col, col) for col in frame)
            assert trace == (sum(range(d)) + t*t * sum(range(d, 2*d))) / (1+t*t)
    print("cyclic pairings for 2 to 5 selected directions checked")


if __name__ == "__main__":
    check_segments()
    check_cascade()
    check_avoidance()
