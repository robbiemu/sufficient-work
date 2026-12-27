"""Verify each claimed radius directly, without a search over sectors."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd

U = (1, 1, 1, 1)


def radius(p):
    assert len(p) == 4 and min(p) >= 0 and max(p) > 0
    return 1-F(4*min(p), sum(p))


def dot(p, q):
    return p[0]*q[0]+p[1]*q[1]+p[2]*q[2]+p[3]*q[3]


def point(j, r):
    n, d = r.numerator, r.denominator
    return tuple(d-n+4*n*(i == j) for i in range(4))


def select(tables, p):
    return tuple(sum(1 << i for i in sorted(range(64), key=lambda i: (-dot(p, tab[i]), i))[:16])
                 for tab in tables)


def parts(mask):
    assert mask > 0 and mask.bit_length() <= 64 and mask.bit_count() == 16
    return [i for i in range(64) if mask >> i & 1], [i for i in range(64) if not mask >> i & 1]


def segment(tables, lo, hi, pair, include_lo, include_hi):
    """The two endpoint checks plus one inner point settle every affine comparison."""
    assert len(pair) == len(tables) == 2
    assert select(tables, tuple(x+y for x, y in zip(lo, hi))) == tuple(pair)
    for tab, mask in zip(tables, pair):
        yes, no = parts(mask)
        for p, closed in ((lo, include_lo), (hi, include_hi)):
            v = [(dot(row, p), -i if closed else 0) for i, row in enumerate(tab)]
            assert min(v[i] for i in yes) >= max(v[i] for i in no)


def witness(tables, row):
    assert row["status"] == "complete"
    w = row["witness"]
    if w is None:
        assert row["radius"] is None
        return
    x, y, hit = w["limit"], w["inside"], w["hit"]
    assert radius(x) == F(row["radius"]) and radius(y) == F(w["interior_radius"])
    assert any(a == min(x) and b == min(y) for a, b in zip(x, y))
    assert (x == y) == hit and (hit or radius(y) > radius(x))
    assert w["limit_good"] == (not hit)
    segment(tables, x, y, w["masks"], hit, True)
    assert (select(tables, x) == tuple(w["masks"])) == hit


def paths(rec):
    assert len(rec["paths"]) == 4
    for j, path in enumerate(rec["paths"]):
        states = [(F(t), after, tuple(pair)) for t, after, pair in path]
        assert states[0] == (F(0), False, tuple(rec["sets"][4:6]))
        for (t, after, pair), (s, at, _) in zip(states, states[1:]+[(F(1), True, None)]):
            assert (t, after) < (s, at)
            assert 0 <= t <= s <= 1
            segment(rec["tables"], point(j, t), point(j, s), pair, not after, at)
        yield states


def plane(v):
    k = gcd(*v)
    if next(x for x in v if x) < 0:
        k = -k
    return tuple(x//k for x in v)


def possible(pts, strict):
    # A positive combination of all vertices is strict unless a whole face is excluded.
    return bool(pts) and all(any(a not in faces for faces in pts.values()) for a in strict)


def clip(pts, strict, h):
    """A new vertex on a transversal cut shares two independent planes with its edge."""
    a = plane(h)
    sides = [{}, {}]
    d = {v: dot(h, v) for v in pts}
    for v, faces in pts.items():
        if d[v]:
            sides[int(d[v] < 0)][v] = faces
        else:
            for side in sides:
                side[v] = faces | {a}
    for x, y in product((v for v in pts if d[v] > 0), (v for v in pts if d[v] < 0)):
        shared = pts[x] & pts[y]
        if len(shared) < 2:
            continue
        w = tuple(d[x]*j-d[y]*i for i, j in zip(x, y))
        v = tuple(i//gcd(*w) for i in w)
        for side in sides:
            side[v] = shared | {a}
    for side, required in zip(sides, (strict, strict | {a})):
        if possible(side, required):
            yield side, required


def cover(tables):
    @lru_cache(maxsize=5000)
    def scores(k, v):
        return tuple(dot(row, v) for row in tables[k])

    def next_cut(pts, strict, pair):
        for k, mask in enumerate(pair):
            yes, no = parts(mask)
            for v in pts:
                s = scores(k, v)
                i = min(yes, key=s.__getitem__)
                j = max(no, key=s.__getitem__)
                if s[i] > s[j]:
                    continue
                if s[i] < s[j]:
                    return k, min(i, j), max(i, j)
                # A priority reversal can occur only on its entire equality face.
                for x in yes:
                    if s[x] == s[i]:
                        for y in no:
                            if y < x and s[y] == s[i]:
                                face = {z: f for z, f in pts.items()
                                        if scores(k, z)[x] == scores(k, z)[y]}
                                if possible(face, strict):
                                    return k, y, x

    @lru_cache(maxsize=12)
    def all_pairs(r, closed):
        assert 0 <= r <= 1
        if not r:
            return {select(tables, U)} if closed else set()
        faces = {j: plane(tuple(4*r.denominator*(i == j)-r.denominator+r.numerator
                               for i in range(4))) for j in range(4)}
        pts = {point(j, r): set(faces.values())-{faces[j]} for j in range(4)}
        stack = [(pts, set() if closed else set(faces.values()))]
        pairs = set()
        while stack:
            pts, strict = stack.pop()
            p = tuple(map(sum, zip(*pts)))
            pair = select(tables, p)
            test = next_cut(pts, strict, pair)
            if test is None:
                pairs.add(pair)
                continue
            k, i, j = test
            h = tuple(x-y for x, y in zip(tables[k][i], tables[k][j]))
            children = list(clip(pts, strict, h))
            assert len(children) == 2
            stack.extend(children)
        return pairs
    return all_pairs
