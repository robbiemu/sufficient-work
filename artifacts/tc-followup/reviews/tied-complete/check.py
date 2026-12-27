"""Independent certificates for the tied block and the measured 330 entries."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement
from math import isqrt, sqrt
from pathlib import Path
import gzip
import json

X = Path(__file__).resolve().parents[2]
I, Q = range(64), range(64, 68)
PAIRS = list(combinations_with_replacement(range(68), 2))
SEEN = [e for e, (i, j) in enumerate(PAIRS) if i == j or j >= 64]
GRID, SCALE = 2**80, 10**12


def read(path):
    return json.loads((X / path).read_bytes())


def forward(parts):
    x = 0.0
    for v in parts:
        x += v
    return F(x)


def archive(base, panel, field):
    a = base.copy()
    h, d, n = [panel[k][field] for k in ("H", "d", "n")]
    for k in SEEN:
        i, j = PAIRS[k]
        if i in Q:
            a[i, j] = (F(h[i-64][j-64])+F(h[j-64][i-64]))/2
        else:
            a[i, j] = F(n[i] if i == j else d[i][j-64])
    return a


def contained(a, old):
    for k in SEEN:
        i, j = PAIRS[k]
        assert (1024*(a[i, j]-old[i, j]))**2 < old[i, i]*old[j, j]


def positive(n, entry):
    """Certify 2^192 A = L L^t + strictly diagonally dominant positive remainder."""
    lower, slack = [], [0]*n
    for i in range(n):
        row = []
        for j in range(i+1):
            a = entry(j, i)*2**192
            assert a.denominator == 1
            tail = row if i == j else lower[j][:j]
            r = int(a) - dot(row, tail)
            if i == j:
                v = isqrt(r-2**144)
                slack[i] += r-v*v
            else:
                d = lower[j][j]
                v = (r+d//2)//d
                slack[i] -= abs(r-v*d)
                slack[j] -= abs(r-v*d)
            row.append(v)
        lower.append(row)
    assert min(slack) > 0


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def rank(keys):
    return sorted(I, key=lambda i: (-keys[i], i))


def order(a, p, strict=False):
    keys = []
    for i in I:
        v = dot([a[i, j] for j in Q], p)
        assert a[i, i] > 0
        keys.append(v*abs(v)/a[i, i])
    assert not strict or len(set(keys)) == 64
    assert sum(p[i-64]*p[j-64]*a[min(i, j), max(i, j)] for i in Q for j in Q) > 0
    return rank(keys)


def coeff(winners):
    return [4*(i in winners[:16])-1 for i in I]


def moments(a, c, f):
    def apply(u):
        return [dot(u, (a[min(i, j), max(i, j)] for i in I)) for j in I]
    x, y = apply(c), apply(f)
    return dot(c, x), dot(f, y), dot(c, y)


def project(a, c, f):
    # Eliminate one query direction at a time, ending with the 64 Schur diagonals.
    d = {(i, j): a[i, j] for i in range(68) for j in Q if i <= j}
    n = [a[i, i] for i in I]
    x = y = z = 0
    for k in reversed(Q):
        pivot = d[k, k]
        assert pivot > 0
        col = [d[i, k] for i in range(k)]
        u, v = dot(c, col[:64]), dot(f, col[:64])
        x, y, z = x+u*u/pivot, y+v*v/pivot, z+u*v/pivot
        n = [n[i]-col[i]**2/pivot for i in I]
        for j in range(64, k):
            for i in range(j+1):
                d[i, j] -= col[i]*col[j]/pivot
    assert min(x, y) > 0 and min(n) >= 0
    r = [F(isqrt(int(t*GRID**2)), GRID) for t in n]
    assert all(b*b <= t < (b+F(1, GRID))**2 for b, t in zip(r, n))
    return (x, y, z), r


def common(r, c, f, identities=()):
    sides = [abs(c[i])*r[i] for i in I if c[i] == f[i]]
    # Merge identical common rows for the polygon test.
    for group in identities:
        if max(group) < 64:
            assert len({(c[i], f[i], r[i]) for i in group}) == 1
            i = group[0]
            if c[i] == f[i]:
                side = abs(c[i])*r[i]
                for _ in group:
                    sides.remove(side)
                sides.append(len(group)*side)
    assert 2*(max(sides)+F(192, GRID)) < sum(sides)
    return sum(sides)


def cosine(m, a=0, b=0, err=0):
    """Enclose both residual coordinates with a common error, truncate signed cosine."""
    x, y, z = m
    xs, ys, zs = x+a*a, y+b*b, z+a*b
    gap = (2*max(abs(a), abs(b))+err)*err
    assert min(xs, ys, abs(zs)) > gap
    lo = isqrt(int(SCALE**2*(abs(zs)-gap)**2/((xs+gap)*(ys+gap))))
    hi = isqrt(int(SCALE**2*(abs(zs)+gap)**2/((xs-gap)*(ys-gap))))
    assert lo == hi
    return lo if zs > 0 else -lo


def switched(r, c, f):
    return sum(r[i] for i in I if c[i] > f[i]), sum(r[i] for i in I if f[i] > c[i])


def sharp(tag, m, blocks, c, f, digits, lam):
    """Strict lower certificate and a feasible witness in the same trillionth."""
    x, y, z = m
    rho, lam = F(digits, SCALE), F(lam, 10**9)
    a = 2-rho*(lam+1/lam)
    assert lam > 0 and a > 0
    s = rho*(lam-1/lam)/a
    assert abs(s) < 1
    low = high = 0
    for r in blocks:
        u, v = switched(r, c, f)
        total = u+v+F(6, GRID)
        assert 3*total < common(r, c, f)
        low += 4*(u+v)**2
        high += 4*total**2
    assert 2*z-rho*(lam*x+y/lam) > 4*(1-rho**2)*high/a
    # Realize opposite switches with midpoint s times the residual half difference.
    assert z+(s*s-1)*high > 0
    assert (z+(s*s-1)*low)**2 < F(digits+1, SCALE)**2*(x+(s+1)**2*low)*(y+(s-1)**2*low)
    print(tag, "minimum between", digits, "and", digits+1, "trillionths")


def tied(g, z, full):
    p, j, cross = [dict(zip(PAIRS, map(F, v), strict=True)) for v in g[:3]]
    exact = {k: sum(map(F, col)) for k, col in zip(PAIRS, zip(*g, strict=True), strict=True)}
    p0, full0 = archive(p, z, "head"), archive(full, z, "full")
    for src, old, count in ((p, p0, 299), (full, full0, 296)):
        assert sum(src[e] != old[e] for e in PAIRS) == count
        contained(src, old)
    w = (8, 8, 9, 9)
    scores = [[dot(row, w) for row in keys] for keys in z["tables"]]
    assert all(len(set(s)) == 64 for s in scores)
    h, b = map(rank, scores)
    assert h == order(p, w, True) == order(p0, w, True)
    assert b == order(full, w, True) == order(full0, w, True) == order(exact, w, True)
    assert set(h[:16])-set(b[:16]) == {13, 26, 28}
    assert set(b[:16])-set(h[:16]) == {35, 42, 52}
    c, f = coeff(h), coeff(b)
    ids = (43, 29, 14, 3, 61, 12, 24, 21, 35, 30, 16, 34)
    val = (-3, -2, 1, -2, 2, -1, 4, -2, -1, 3, 3, 13)
    v = dict(zip(ids, val, strict=True))
    q = sum(v[i]*v[k]*(1+(i != k))*(j[i, k]+cross[i, k]) for i in v for k in v if i <= k)
    assert -224 < q < -223
    print("input plus cross, negative quadratic form", q)
    # The cross summary is the sum of the two directional products.
    for src in (p, p0):
        def entry(i, k):
            if k < 68:
                return src[i, k]
            if i >= 68:
                return j[i-68, k-68]
            return cross[min(i, k-68), max(i, k-68)]/2
        positive(136, entry)
    print("public_relations, joint positive for both readouts, strict orders")
    for name, a, head in (("forward", full, p), ("exact", exact, p), ("archived", full0, p0)):
        t = {e: head[e]+j[e]+cross[e] for e in PAIRS}
        rem = {e: a[e]-t[e] for e in PAIRS}
        positive(68, lambda i, k: rem[i, k])
        m, r = project(rem, c, f)
        assert min(r) > 0 and common(r, c, f) > 0
        fixed = [u+v for u, v in zip(m, moments(t, c, f), strict=True)]
        left, right = switched(r, c, f)
        seen = [cosine(fixed, 3*left-s*right, 3*s*right-left, F(12, GRID)) for s in (1, -1)]
        ref = cosine(moments(a, c, f))
        assert seen == [930789762914, 711722547419] and ref == 932148936416
        print(name, "tied", *seen, "all entries", ref, "trillionths")
        sharp(name+" fixed", fixed, [r], c, f, 703907031061, 953931800)
        mt, rt = project(t, c, f)
        split = [u+v for u, v in zip(m, mt, strict=True)]
        sharp(name+" split", split, [r, rt], c, f, 667774509973, 957038346)


def measured(a, z, trial, saved, identities):
    p = trial["p"]
    keys = [dot([F(v/sqrt(n)) for v in row], p)
            for n, row in zip(z["n"]["head"], z["d"]["head"], strict=True)]
    h, b = rank(keys), order(a, p)
    assert h == saved["head"] == trial["head"] and b == saved["full"]
    old = archive(a, z, "full")
    contained(a, old)
    assert set(order(old, p)[:16]) == set(b[:16])
    mask = sum(1 << i for i in b[:16])
    answer, = [u for u in trial["results"] if u["full"] == mask]
    assert answer["source"] == "original"
    c, f = coeff(h), coeff(b)
    m, r = project(a, c, f)
    for group in identities:
        def row(i):
            return [a[i, i]]+[a[min(i, k), max(i, k)] for k in Q]
        assert all(row(i) == row(group[0]) for i in group)
        if max(group) >= 64:
            assert all(r[i] == 0 for i in group if i < 64)
    shift = 4*F(answer["shift"])
    assert abs(shift) < common(r, c, f, identities)
    u, v = switched(r, c, f)
    err = F(192, GRID)
    bad = cosine(m, shift+3*u+v, shift-u-3*v, err)
    signs = [r[i] if c[i]+f[i] > 0 else -r[i] for i in I]
    good = cosine(m, dot(c, signs), dot(f, signs), err)
    assert bad+1 < 4*SCALE//5 < good
    assert all(float(round(F(max(0, bad+j), SCALE), 9)) == answer["display"] for j in (0, 1))
    assert good//10**6 == answer["companion_millionths"]
    return bad, good


def main():
    assert len(SEEN) == 330 and len(PAIRS) == 2346
    data = read("span/order-range.json")
    refs = read("span/order-measured.json")
    panels = read("span/rays.json")
    ids = read("span/qwen-classes.json")
    pairs = []
    for i, panel in enumerate(data["unrestricted"]):
        targets = [k for k, v in enumerate(panel["requests"]) if not v["outcomes"]["direction"]]
        if not targets:
            continue
        raw = (X / f"selection/qwen/final-{i:02}.json.gz").read_bytes()
        assert sha256(raw).hexdigest() == refs[i]["sha256"]
        rec = json.loads(gzip.decompress(raw))
        assert rec["idx"] == panel["idx"] == panels[i]["idx"] == ids[i]["idx"] == i
        assert rec["subject"] == panel["subject"] == refs[i]["subject"] == panels[i]["subject"]
        assert rec["code"]["qwen.py"] == sha256((X / "selection/qwen.py").read_bytes()).hexdigest()
        g = rec["grams"]
        assert len(g) == 52 and rec["groups"][:3] == ["readout", "input", "cross"]
        keys = range(len(PAIRS)) if i == 4 else SEEN
        a = {PAIRS[k]: forward(row[k] for row in g) for k in keys}
        if i == 4:
            assert rec["subject"] == "public_relations"
            tied(g, panels[i], a)
        for k in targets:
            trial, saved = panel["requests"][k], refs[i]["requests"][k]
            assert saved["p"] == trial["p"] == [int(k == 0 or k == j+1) for j in range(4)]
            pairs.append(measured(a, panels[i], trial, saved, ids[i]["repeated"]))
            print("measured", i, k, *pairs[-1])
        del rec, g, a, raw
    assert len(pairs) == 24
    print("paired", len(pairs), "highest adverse", max(x for x, y in pairs),
          "lowest companion", min(y for x, y in pairs), "trillionths")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
