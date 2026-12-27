"""Independent checks in sum and difference coordinates. Python 3.11."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import isqrt, prod
from pathlib import Path
import gzip
import json

ROOT = Path(__file__).resolve().parents[2]
ALPHA, TARGET = Q(1, 20), Q(807, 1000)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def parity():
    rows = [(2, 1, 1)]*15 + [(1, 1, -2), (-1, 1, 2)] + [(-2, 1, -1)]*47
    assert all(dot(r, r) == 6 for r in rows)
    # Signed square of each score, dropping the common denominator for full.
    head = [Q(a*abs(a), a*a+b*b) for a, b, _ in rows]
    full = [a+c for a, _, c in rows]
    c = [Q(x > 0)-Q(1, 4) for x in head]
    d = [Q(x > 0)-Q(1, 4) for x in full]
    assert c[15:17] == d[16:14:-1] == [Q(3, 4), -Q(1, 4)]
    assert c.count(Q(3, 4)) == d.count(Q(3, 4)) == 16
    assert sum(map(abs, c)) == sum(map(abs, d)) == 24
    p, q = [[dot(mask, col)/100 for col in zip(*rows)] for mask in (c, d)]
    assert dot(p, p) == dot(q, q) == Q(53, 200) > Q(24, 50)**2
    v, w = ([a+k*b for a, b in zip(p, q)] for k in (1, -1))
    assert dot(v, w) == 0 and dot(v, v) == Q(529, 500) > 1
    H, W = 1-Q(6, 10000), 1-dot(w, w)
    h, t = Q(17, 50), Q(21, 50)
    B = h+t*t/W
    fill = H-Q(4, 9)*(3*B+t*t/W)
    U = Q(47, 5)-dot(v, v)-16*B
    assert 0 < U < 1 and 0 < W/4 < H < 1 and H > Q(20, 23)**2
    assert 0 < fill < Q(1, 4)
    # Tetrahedron components in three axes of squared length B.
    tetra = [r for r in product((-1, 1), repeat=3) if prod(r) == 1]
    counts = Counter()
    lengths = []
    for signs in product((-1, 1), repeat=4):
        s = sum(signs)
        R = dot(v, v)+U+B*sum(dot(col, signs)**2 for col in zip(*tetra))+t*t*s*s/W
        T = s*t
        assert R == Q(47, 5)-h*s*s and R > 1
        lengths.append((R+1-2*abs(T))/4)
        cosine2 = (R-1)**2/((R+1)**2-4*T*T)
        assert cosine2 > TARGET**2 if prod(signs) == 1 else cosine2 < Q(16, 25)
        for i in range(4):
            counts[i, signs[:i]+signs[i+1:]] += prod(signs)
    assert min(lengths) == Q(2, 5) and len(counts) == 32 and not any(counts.values())
    print("parity, omitted-coordinate paths, minimum square, gain", len(counts),
          min(lengths), ALPHA*(25*TARGET**2-16)/(41*50**4))


def gram(panel):
    path = ROOT / "selection/qwen" / f"final-{panel['idx']:02}.json.gz"
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == panel["sha256"]
    blocks = json.loads(gzip.decompress(raw))["grams"]
    G = [[0]*68 for _ in range(68)]
    for k, (i, j) in enumerate(combinations_with_replacement(range(68), 2)):
        x = 0.
        for block in blocks:
            x += block[k]
        n, d = x.as_integer_ratio()
        assert (1 << 64) % d == 0
        G[i][j] = G[j][i] = (n << 64)//d
    return G


def plan(G, c, d):
    n = len(c)
    R = [1+isqrt(G[i][i]-1) for i in range(n)]
    C, F = (dot(R, map(abs, mask)) for mask in (c, d))
    # Eliminate the query block. The two final columns are the update dots.
    mat = [list(map(Q, row[n:]))+[dot(row[:n], m) for m in (c, d)] for row in G[n:]]
    p = q = total = 0
    while mat:
        row = mat.pop(0)
        pivot, a, b = row[0], row[-2], row[-1]
        assert pivot > 0
        p += a*a/pivot
        q += b*b/pivot
        total += (a+b)**2/pivot
        mat = [[x-u[0]*y/pivot for x, y in zip(u[1:], row[1:])] for u in mat]
    w = [x-y for x, y in zip(c, d)]
    ids = [i for i, t in enumerate(w) if t]
    D = sum(w[i]*w[j]*G[i][j] for i in ids for j in ids)
    assert C > 0 and F > 0 and 2500*p >= C*C and 2500*q >= F*F
    gate = 1 if total >= D else 2 if (D-total)**2 <= Q(256, 25)*p*q else 0
    gain = ALPHA*(25*TARGET**2-16)*p*q/(41*C*C*F*F)
    return R, C, F, D, gate, gain


def audit(G, c, d, setup):
    r, C, F, D, gate, gain = setup
    v, w = ([x+k*y for x, y in zip(c, d)] for k in (1, -1))
    n = len(c)
    gv, gw = ([dot(row[:n], m) for row in G[:n]] for m in (v, w))
    R, T = dot(v, gv), dot(w, gv)
    assert D == dot(w, gw) and T == dot(v, gw)
    length = (R+D)**2-4*T*T
    assert length > 0 and R+D > 0
    truth = R >= D and 25*(R-D)**2 >= 16*length
    high = R >= D and (R-D)**2 >= TARGET**2*length
    def accept(A, B, mass):
        score = 9*(A*A+D*D)-82*A*D+64*B*B
        return ALPHA*Q(656*mass+score, 656*(C*F)**2) if gate else Q(0)
    release = accept(R, T, (C*F)**2)
    assert 0 <= release <= 2*ALPHA and (truth or release <= ALPHA)
    assert not (high and gate) or release >= ALPHA+gain
    probes = touched = Q(0)
    for i, j in enumerate(v):
        if w[i] or not gate:
            continue
        a = abs(c[i])*r[i]
        mass = ((C-a)*(F-a))**2
        avoid = accept(R-2*j*gv[i]+j*j*G[i][i], T-j*gw[i], mass)
        miss = Q(mass, (C*F)**2)
        assert 0 <= avoid <= min(miss, release) and release-avoid <= 1-miss
        probes += 1-miss
        touched += release-avoid
    paid = len(w)-w.count(0)
    fallback = (n-paid)*(1-release)-(probes-touched)
    assert fallback >= 0
    return truth, high, release, paid, probes, fallback


def tiny():
    vec = [(1, 0, 0), (0, 1, 1), (-2, 0, -2), (-2, 0, -2), (1, 0, 2)]
    G = [[dot(a, b) for a in vec] for b in vec]
    c, d = [3, -1, -1, -1], [-1, 3, -1, -1]
    setup = plan(G, c, d)
    r, C, F = setup[:3]
    truth, high, release, paid, probes, fallback = audit(G, c, d, setup)
    mass = approved = reads = cost = 0
    for i, j, k, l in product(range(4), repeat=4):
        coeff = c[i]*d[j]*c[k]*d[l]
        scale = r[i]*r[j]*r[k]*r[l]
        p = Q(abs(coeff)*scale, (C*F)**2)
        H = 25*G[i][j]*G[k][l]-16*G[i][k]*G[j][l]
        u = ALPHA*(1+Q(H if coeff > 0 else -H, 41*scale))
        assert 0 <= u <= 2*ALPHA
        new = len({i, j, k, l}-{0, 1})
        mass += p
        approved += p*u
        reads += p*new
        cost += p*(u*(2+new)+(1-u)*4)
    assert not truth and not high and mass == 1 and approved == release <= ALPHA
    assert reads == probes and cost == paid+probes+fallback
    print("256 draws, approval, cost", release, cost)


def report(values, digits=15):
    # Floor each contribution at 24 decimal places, then certify displayed digits.
    a = sum(x*10**24//1 for x in values)
    step = 10**(24-digits)
    assert a//step == (a+len(values))//step
    whole, part = divmod(a//step, 10**digits)
    return f"{whole}.{part:0{digits}d}"


def archive():
    info = ROOT / "information"
    base = json.loads((info/"common.json").read_bytes())["panels"]
    source = json.loads((info/"switch.json").read_bytes())["panels"]
    keys = set()
    rows = []
    ordered = 0
    for panel, src in zip(base, source, strict=True):
        assert panel["idx"] == src["idx"]
        if not panel["rows"]:
            continue
        G = gram(src)
        expected = {(x["a"], x["b"]): Q(x["switch"]) for x in src["rows"] if "switch" in x}
        for item in panel["rows"]:
            if item["chain"][0] != "both":
                continue
            a, b = item["a"], item["b"]
            keys.add((src["idx"], a, b))
            assert a.bit_count() == b.bit_count() == 16 and a != b
            c, d = ([3 if m & (1 << i) else -1 for i in range(64)] for m in (a, b))
            setup = plan(G, c, d)
            _, _, _, D, gate, gain = setup
            assert D == (1 << 68)*expected[a, b] > 0
            truth, high, release, paid, probes, fallback = audit(G, c, d, setup)
            assert truth == item["truth"] and paid == item["switch"] == (a ^ b).bit_count()
            assert item["charged"] == paid+len(item["chain"])-1
            ordered += item["charged"]
            rows.append((gate, truth, high, paid, gain, release, probes, fallback))
    assert len(rows) == len(keys) == 645 and len(base) == 26
    print("requests, panels, ordered returns", len(keys), len({i for i, _, _ in keys}), ordered)
    for g in (1, 2, 0):
        part = [r for r in rows if r[0] == g]
        print("gate, count, pass, high, switches", g, len(part), *(sum(t[k] for t in part) for k in (1, 2, 3)))
    gains = sorted(r[4] for r in rows if r[0])
    print("gain", *(report([gains[k]], 20) for k in (0, len(gains)//2, -1)))
    for truth in (True, False):
        part = [r[5] for r in rows if r[0] and r[1] == truth]
        print("pass, count, approvals, maximum", truth, len(part), report(part), report([max(part)], 16))
    print("switches, new, fallback, total", sum(r[3] for r in rows),
          report([r[6] for r in rows]), report([r[7] for r in rows]),
          report([r[3]+r[6]+r[7] for r in rows]))
    print("blind, gated and all", *(sum(64-(64-r[3])*ALPHA if r[0] or all_rows else 64 for r in rows)
                                    for all_rows in (False, True)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parity()
    tiny()
    archive()
