"""Independent exact geometry audit for public_relations. Python 3.11."""
import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]
ROWS, BANK, ALL = range(64), range(64, 68), range(68)
SCALE, GRID = 2**160, 2**96
W = (8, 8, 9, 9)


def scale(x):
    p, q = x.as_integer_ratio()
    n, r = divmod(SCALE*p, q)
    assert not r
    return n


def expand(v):
    assert len(v) == 68*69//2
    a = [[0]*68 for _ in ALL]
    for i in ALL:
        for j in range(i, 68):
            a[i][j] = a[j][i] = v[i*68-i*(i-1)//2+j-i]
    return a


def archive(a, z, key):
    b = [row[:] for row in a]
    h = z["H"][key]
    for i in ROWS:
        b[i][i] = scale(z["n"][key][i])
        for j in BANK:
            b[i][j] = b[j][i] = scale(z["d"][key][i][j-64])
    for i, j in product(range(4), repeat=2):
        b[64+i][64+j] = scale((F(h[i][j])+F(h[j][i]))/2)
    return b


def diff(a, b):
    return [[a[i][j]-b[i][j] for j in ALL] for i in ALL]


def positive(a):
    # Subtract n I after flooring an n by n Schur complement. This is a
    # Loewner lower bound since the rounding error has row sums below n.
    while a:
        p = a[0][0]
        assert p > 0
        n = len(a)-1
        ix = range(1, n+1)
        a = [[a[i][j]+(-a[i][0]*a[0][j])//p-n*(i == j) for j in ix] for i in ix]


def form(a, x, y):
    return sum(v*w*a[i][j] for i, v in enumerate(x) for j, w in enumerate(y))


def ranking(a):
    def score(i):
        d = sum(a[i][j]*W[j-64] for j in BANK)
        return F(d*abs(d), a[i][i])
    scores = list(map(score, ROWS))
    assert len(set(scores)) == 64
    return sorted(ROWS, key=scores.__getitem__, reverse=True)


def rankings(z, pairs):
    sets = []
    obs = [(i, j) for j in ALL for i in range(j+1) if i == j or j in BANK]
    assert len(obs) == 330
    for table, (a, b), count in zip(z["tables"], pairs, (299, 296), strict=True):
        assert sum(a[i][j] != b[i][j] for i, j in obs) == count
        assert all((1024*(a[i][j]-b[i][j]))**2 < a[i][i]*a[j][j] for i, j in obs)
        keys = [sum(x*w for x, w in zip(row, W, strict=True)) for row in table]
        order = sorted(ROWS, key=keys.__getitem__, reverse=True)
        assert len(set(keys)) == 64 and order == ranking(a) == ranking(b)
        sets.append(set(order[:16]))
    h, f = sets
    assert h-f == {13, 26, 28} and f-h == {35, 42, 52}
    print("strict orders, switched", sorted(h-f), sorted(f-h))
    # Two explicit losing comparisons cover each even ray, one each odd ray.
    def loses(t, i, k, j, q):
        v = [x-y for x, y in zip(z["tables"][t][i], z["tables"][t][k], strict=True)]
        return (25-q)*sum(v)+4*q*v[j] < 0
    for j, q in product((0, 2), (0, 1)):
        assert loses(0, 28, 52, j, q) and loses(1, 35, 13, j, 1+24*q)
    assert all(loses(0, 28, 42, j, q) for j, q in product((1, 3), (0, 25)))
    print("all four rays excluded by comparisons at 0, 1/25 or 1")
    return [[4*(i in s)-1 for i in ROWS] for s in sets]


def minor(a, i, j):
    return [r[:j]+r[j+1:] for k, r in enumerate(a) if k != i]


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j*x*det(minor(a, 0, j)) for j, x in enumerate(a[0]))


def project(a, c, b):
    h = [row[64:] for row in a[64:]]
    d = [row[64:] for row in a[:64]]
    adj = [[(-1)**(i+j)*det(minor(h, j, i)) for j in range(4)] for i in range(4)]
    delta = det(h)
    assert delta > 0
    def fit(w):
        return [sum(w[i]*d[i][j] for i in ROWS) for j in range(4)]
    u, v = fit(c), fit(b)
    m = [F(form(adj, x, y), SCALE*delta) for x, y in ((u, u), (v, v), (u, v))]
    r = [isqrt((a[i][i]*delta-form(adj, d[i], d[i]))*GRID**2//(SCALE*delta))
         for i in ROWS]
    assert min(r) > 0
    return m, r


def bounds(m, r, switched):
    x, y, z = m
    cap = F(4*sum(r[i]+1 for i in switched), GRID)
    return x+y+2*z, x+y-2*z+cap**2


def floor_cos(x, y, z):
    assert min(x, y, z) > 0
    return isqrt(int(10**24*z*z/(x*y)))


def show(k):
    assert 0 <= k < 10**12
    return f"0.{k:012d}"


def lower(label, a, fixed, c, b):
    switched = [i for i in ROWS if c[i] != b[i]]
    totals = [bounds(*project(m, c, b), switched) for m in (fixed, diff(a, fixed))]
    l, d = map(sum, zip(*totals))
    assert l > d > 0
    ratio = (l-d)/(l+d)
    k = int(10**12*ratio)
    assert ratio > F(k, 10**12)
    print(label, "split, universal cosine above", show(k))
    return ratio


def witness(label, a, fixed, c, b):
    hidden = diff(a, fixed)
    positive(hidden)
    m, r = project(hidden, c, b)
    x, y, z = [p+F(form(fixed, u, v), SCALE)
               for p, (u, v) in zip(m, ((c, c), (b, b), (c, b)), strict=True)]
    common = [i for i in ROWS if c[i] == b[i]]
    assert sum(abs(c[i])*r[i] for i in common) > 2*max(abs(c[i])*(r[i]+1) for i in common)
    left = sum(r[i] for i in ROWS if c[i] > b[i])
    right = sum(r[i] for i in ROWS if c[i] < b[i])
    out = []
    for s in (1, -1):
        corners = [(F(3*l-s*t, GRID), F(-l+3*s*t, GRID))
                   for l, t in product((left, left+3), (right, right+3))]
        p, q = zip(*corners)
        assert min(p)*max(p) > 0 and min(q)*max(q) > 0
        vals = [floor_cos(x+l*l, y+t*t, z+u*v) for l, t, u, v in product(p, q, p, q)]
        assert min(vals) == max(vals)
        out.append(vals[0])
    assert out[0] > 800_000_000_000 > out[1]+1
    print(label, *map(show, out))


def main():
    z = json.loads((BASE/"span/rays.json").read_bytes())[4]
    data = json.loads(gzip.decompress((BASE/"selection/qwen/final-04.json.gz").read_bytes()))
    assert data["subject"] == z["subject"] == "public_relations" and data["idx"] == z["idx"] == 4
    assert data["code"]["qwen.py"] == sha256((BASE/"selection/qwen.py").read_bytes()).hexdigest()
    assert data["groups"][:3] == ["readout", "input", "cross"] and len(data["grams"]) == 52
    g = data["grams"]
    # Python 3.11 float sum uses the recorded forward order.
    a = expand([scale(sum(col, 0.)) for col in zip(*g, strict=True)])
    exact = expand([sum(map(scale, col)) for col in zip(*g, strict=True)])
    p, u, cross = [expand(list(map(scale, group))) for group in g[:3]]
    a0, p0 = archive(a, z, "full"), archive(p, z, "head")
    c, b = rankings(z, ((p0, p), (a0, a)))
    assert ranking(exact) == ranking(a)
    zero = [[0]*68 for _ in ALL]
    for name, full, fixed in (("old, list", a0, zero), ("old, P", a0, p),
                              ("old, P0", a0, p0), ("forward, P", a, p)):
        witness(name, full, fixed, c, b)
    assert lower("old", a0, p0, c, b) > F(679, 1000)
    for name, m in (("forward", a), ("exact sum", exact), ("adjusted", a0)):
        print(name, "centered", show(floor_cos(*[F(form(m, v, w), SCALE)
              for v, w in ((c, c), (b, b), (c, b))])))
    ic = [[u[i][j]+cross[i][j] for j in ALL] for i in ALL]
    v = [0]*68
    for j, k in zip((43, 29, 14, 3, 61, 12, 24, 21, 35, 30, 16, 34),
                    (-3, -2, 1, -2, 2, -1, 4, -2, -1, 3, 3, 13), strict=True):
        v[j] = k
    q = F(form(ic, v, v), SCALE)
    assert -224 < q < -223
    print("input plus cross, negative form", q)
    half = [[x//2 for x in row] for row in cross]
    assert all(2*half[i][j] == cross[i][j] for i, j in product(ALL, repeat=2))
    for readout, full, label in ((p, a, "forward, tied"), (p0, a0, "old, adjusted tied")):
        positive([x+y for x, y in zip(readout+half, half+u, strict=True)])
        tied = [[readout[i][j]+ic[i][j] for j in ALL] for i in ALL]
        witness(label, full, tied, c, b)
        assert F(2, 3) < lower(label, full, tied, c, b) < F(679, 1000)
        if readout is p:
            witness("exact sum, tied", exact, tied, c, b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
