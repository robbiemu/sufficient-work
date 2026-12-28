"""Check the listed full masks, their paired witnesses and the numerical bank.

Uses no imports from the submitted implementation. All squared quantities are
scaled by T**2. Division in the displayed cosines is for comparison only.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cmp_to_key, reduce
from hashlib import sha256
from itertools import combinations
from math import fsum, isqrt, sqrt
from operator import add
from pathlib import Path
import gzip
import json

X = Path(__file__).resolve().parents[2]
SPAN = X / "span"
T, P = 1 << 96, 1 << 52
I, J = range(64), range(4)
GOALS = ("kendall", "recall", "exact", "direction")


def read(path):
    return json.loads(path.read_bytes())


def scaled(x):
    n, d = x.as_integer_ratio()
    assert T*T % d == 0
    return n*(T*T//d)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def combine(c, d):
    return [dot(c, col) for col in zip(*d, strict=True)]


def mask(order):
    assert sorted(order) == list(I)
    return sum(1 << i for i in order[:16])


def coeff(m):
    assert 0 < m < 2**64 and m.bit_count() == 16
    return [4*((m >> i) & 1)-1 for i in I]


def ranking(n, d, p):
    a = [dot(row, p) for row in d]
    assert min(n) > 0

    def compare(i, j):
        if (a[i] < 0) != (a[j] < 0):
            return 1 if a[i] < 0 else -1
        gap = a[i]**2*n[j] - a[j]**2*n[i]
        return (1 if a[i] < 0 else -1)*((gap > 0)-(gap < 0))

    order = sorted(I, key=cmp_to_key(compare))
    distinct = 1 + sum(bool(compare(i, j)) for i, j in zip(order, order[1:]))
    return order, distinct


def factor(h):
    """Exact LDL by successive rank-one subtractions. Return the solve map."""
    r = [list(map(F, row)) for row in h]
    pivots, columns = [], []
    for k in J:
        v = r[k][k]
        assert v > 0
        pivots.append(v)
        col = [z/v for z in r[k]]
        columns.append(col)
        r = [[r[i][j]-v*col[i]*col[j] for j in J] for i in J]

    def solve(u):
        x = list(u)
        for j in J:
            for i in range(j+1, 4):
                x[i] -= columns[j][i]*x[j]
        for i in reversed(J):
            x[i] = x[i]/pivots[i] - sum(columns[i][j]*x[j] for j in range(i+1, 4))
        assert combine(x, h) == list(u)
        return x
    return solve


class Box:
    def __init__(self, z):
        h = z["H"]["full"]
        self.h = [[scaled((F(h[i][j])+F(h[j][i]))/2) for j in J] for i in J]
        self.n = list(map(scaled, z["n"]["full"]))
        self.d = [list(map(scaled, row)) for row in z["d"]["full"]]
        diag = self.n + [self.h[i][i] for i in J]
        assert min(diag) > 0 and all(u % 1024 == 0 for u in diag)
        self.e = [[isqrt(u*v)//1024+1 for v in diag[64:]] for u in diag]
        self.lift = [[v + (v//1024 if i == j else 0) for j, v in enumerate(row)]
                     for i, row in enumerate(self.h)]
        solve = factor(self.lift)
        self.fits = [[round(P*v) for v in solve(row)] for row in self.d]
        self.radii = []
        for i, w in enumerate(self.fits):
            a = list(map(abs, w))
            upper = P*P*(self.n[i]*1025//1024)
            upper += 2*P*(dot(a, self.e[i])-dot(w, self.d[i]))
            upper += dot(w, combine(w, self.h)) + dot(a, combine(a, self.e[64:]))
            self.radii.append(isqrt(upper)+1)

    def contains(self, n, d, h):
        assert len(n) == len(d) == 64 and len(h) == 4
        assert all(len(row) == 4 for row in d+h) and h == list(map(list, zip(*h)))
        assert all(1024*abs(x-y) <= x for x, y in zip(self.n, n))
        for i, row in enumerate(d+h):
            u = self.n[i] if i < 64 else self.h[i-64][i-64]
            a = self.d[i] if i < 64 else self.h[i-64]
            assert all((1024*(v-a[j]))**2 <= u*self.h[j][j] for j, v in enumerate(row))

    def defined(self, m):
        c = coeff(m)
        a = combine(c, self.d)
        e = combine(list(map(abs, c)), self.e[:64])
        assert any(abs(x) > y for x, y in zip(a, e))

    def certifies(self, a, b):
        """Lower bound sum squared minus nine times difference squared."""
        c, f = coeff(a), coeff(b)
        s, z = [c[i]+f[i] for i in I], [c[i]-f[i] for i in I]
        u, v = combine(s, self.fits), combine(z, self.fits)
        low = -9*dot(list(map(abs, z)), self.radii)**2
        for i in I:
            for j in J:
                t = 2*P*(s[i]*u[j]-9*z[i]*v[j])
                low += t*self.d[i][j] - abs(t)*self.e[i][j]
        for i in J:
            for j in J:
                t = 9*v[i]*v[j] - u[i]*u[j]
                low += t*self.h[i][j] - abs(t)*self.e[64+i][j]
        assert low > 0

    def point(self, kind, p, b):
        if kind == "original":
            return self.n, self.d, self.h
        assert kind == "stations" and p == [1]*4
        n, d = [], []
        for i in I:
            s = 1 if (b >> i) & 1 else -1
            row = []
            for j in J:
                x = self.n[i]*self.h[j][j]
                assert x >= T**4
                # Inward 40-place dyadic square root, multiplied by T**2/1024.
                grid = T*T//(1 << 40)
                step = (isqrt(x)//grid)*(grid//1024)
                row.append(self.d[i][j]+s*step)
            n.append(self.n[i]*(1023 if s*sum(row) >= 0 else 1025)//1024)
            d.append(row)
        return n, d, self.lift


def witnesses(box, groups, p, a, row, point):
    """Orient one set of residual lengths twice, honoring all known identities."""
    b = row["full"]
    n, d, h = point
    box.contains(n, d, h)
    assert mask(ranking(n, d, p)[0]) == b
    solve = factor(h)
    c, f = coeff(a), coeff(b)
    u, v = combine(c, d), combine(f, d)
    x, y, z = dot(u, solve(u)), dot(v, solve(v)), dot(u, solve(v))
    assert min(x, y) > 0 and z*z <= x*y
    lengths = []
    for i in I:
        square = n[i]-dot(d[i], solve(d[i]))
        r = isqrt(square.numerator//square.denominator)
        lengths.append((r, r+int(r*r != square)))

    # Switched rows oppose one another in the first realization. All rows
    # selected by either set point the same way in the second realization.
    adverse = [(c[i] > f[i])-(c[i] < f[i]) for i in I]
    companion = [1 if max(c[i], f[i]) > 0 else -1 for i in I]
    labels = list(I)
    for group in groups:
        assert len({tuple((d+h)[i]) for i in group}) == 1
        assert len({n[i] if i < 64 else h[i-64][i-64] for i in group}) == 1
        ids = [i for i in group if i < 64]
        if max(group) >= 64:
            assert all(lengths[i] == (0, 0) for i in ids)
        assert len({(adverse[i], companion[i]) for i in ids}) <= 1
        for i in ids:
            labels[i] = ids[0]
    t = 4*T*F(row["shift"])
    common = Counter()
    for i in I:
        if not adverse[i]:
            common[labels[i]] += c[i]
    edges = [(abs(t), abs(t))] + [(abs(k)*lengths[i][0], abs(k)*lengths[i][1])
                                  for i, k in common.items()]
    assert 2*max(r for l, r in edges) <= sum(l for l, r in edges)

    def interval(weights, signs, shift):
        l = r = shift
        for i in I:
            w = weights[i]*signs[i]
            l += w*lengths[i][w < 0]
            r += w*lengths[i][w >= 0]
        return l, r

    def bounds(signs, shift):
        left, right = (interval(w, signs, shift) for w in (c, f))
        products = [z+s*t for s in left for t in right]

        def squares(pair):
            lo, hi = sorted(k*k for k in pair)
            return (0 if pair[0] <= 0 <= pair[1] else lo), hi
        l, r = squares(left)
        m, n = squares(right)
        return min(products), max(products), (x+l)*(y+m), (x+r)*(y+n)

    _, high, low_norm, _ = bounds(adverse, t)
    low, _, _, high_norm = bounds(companion, 0)
    assert 25*max(0, high)**2 < 16*low_norm
    assert low > 0 and 625*low**2 > 576*high_norm
    assert round(sqrt(max(0, high)**2/low_norm), 9) == row["display"]
    assert isqrt((10**12*low**2)//high_norm) == row["companion_millionths"]
    return high < 0


def positive_on_classes(g, groups):
    # Subtract integer outer products. Prove strict diagonal dominance of
    # the remainder using its actual absolute off-diagonal row sums.
    blocks = {}
    for i, row in enumerate(g):
        blocks.setdefault(tuple(row), []).append(i)
    assert [v for v in blocks.values() if len(v) > 1] == groups
    ids = [v[0] for v in blocks.values()]
    a = [[g[i][j] for j in ids] for i in ids]
    err = [0]*len(a)
    for i, row in enumerate(a):
        d = isqrt(row[i]-(1 << 128))
        assert d > 0
        tail = range(i+1, len(a))
        w = [(v+d//2)//d for v in row]
        for j in tail:
            gap = abs(row[j]-d*w[j])
            err[i] += gap
            err[j] += gap
            for k in range(j, len(a)):
                a[j][k] -= w[j]*w[k]
        assert row[i]-d*d > err[i]


def reference(z, groups, saved, pins):
    i = z["idx"]
    path = X/f"selection/qwen/final-{i:02}.json.gz"
    raw = path.read_bytes()
    source = read(SPAN/f"regions/critical-{i:02}.json")
    assert sha256(raw).hexdigest() == source["sha256"] == saved["sha256"]
    data = json.loads(gzip.decompress(raw))
    assert data["idx"] == saved["idx"] == source["idx"] == i
    assert data["subject"] == saved["subject"] == pins["subjects"][i] == z["subject"]
    assert data["ids"] == pins["training"][i] and data["validation"] == pins["four"][i]
    for path in (X/"plans/qwen-pins.json", X/"selection/qwen.py"):
        assert data["code"][path.name] == sha256(path.read_bytes()).hexdigest()
    groups52 = [f"{name}{j}" for j in range(24) for name in ("attention", "mlp")]
    assert data["groups"] == ["readout", "input", "cross", "small"] + groups52
    assert len(data["grams"]) == 52 and all(len(row) == 2346 for row in data["grams"])
    g = [[0]*68 for _ in range(68)]
    for j in range(68):
        for k in range(j, 68):
            index = j*(137-j)//2 + k-j
            value = reduce(add, (row[index] for row in data["grams"]))
            g[j][k] = g[k][j] = scaled(value)
    controls = data["audit"]["control"]
    assert [v["index"] for v in controls] == [0, 60, 64]
    for v in controls:
        j = v["index"]
        assert len(v["values"]) == 4
        for k, parts in enumerate(v["values"], j):
            gap = scaled(fsum(parts)) - g[j][k]
            assert (10**9*gap)**2 < g[j][j]*g[k][k]
    positive_on_classes(g, groups)
    return g


def readout(z):
    keys = [[F(v/sqrt(n)) for v in row]
            for n, row in zip(z["n"]["head"], z["d"]["head"], strict=True)]
    scale = max(v.denominator for row in keys for v in row)
    assert [[v*scale for v in row] for row in keys] == z["tables"][0]
    return keys


def measured(g, head, p, trial):
    full, distinct = ranking([g[i][i] for i in I], [g[i][64:] for i in I], p)
    assert full == trial["full"] and distinct == trial["distinct"]
    assert trial["head"] == head and trial["p"] == p
    a, b = map(mask, (head, full))
    hits = (a & b).bit_count()
    inv = sum((head.index(i) < head.index(j)) != (full.index(i) < full.index(j))
              for i, j in combinations(I, 2))
    assert (hits, inv) == (trial["hits"], trial["inversions"])
    # Expand the centered moments in whole-pool and selected submatrix sums.
    left, right = head[:16], full[:16]
    rows = [sum(row[:64]) for row in g[:64]]
    total = sum(rows)

    def moment(u, v, centered):
        raw = 16*sum(g[i][j] for i in u for j in v)
        return raw + centered*(total-4*sum(rows[i] for i in u+v))

    def angle(centered, label):
        x, y, z = (moment(u, v, centered)
                   for u, v in [(left, left), (right, right), (left, right)])
        assert min(x, y) > 0 and x*y >= z*z
        number = sqrt(z*z/(x*y))*(-1 if z < 0 else 1)
        assert round(number, 10) == trial[label]
        return z >= 0 and 25*z*z >= 16*x*y

    assert angle(False, "raw") == trial["raw_pass"]
    scores = dict(kendall=4*inv <= 2016, recall=hits >= 12, exact=a == b,
                  direction=angle(True, "cosine"))
    assert scores == trial["scored"]
    return scores


def main():
    answers = read(SPAN/"order-range.json")
    adjusted = {v["idx"]: v for v in answers["adjusted"]}
    assert sorted(adjusted) == [11, 14] and len(answers["adjusted"]) == 2
    data = read(SPAN/"rays.json")
    assert len(data) == 26
    identities = read(SPAN/"qwen-classes.json")
    modes = ("unrestricted", "identity")
    counts = {k: Counter() for k in (*modes, "measured")}
    paired, clipped, passes, fixed = {}, 0, [], 0
    panels = list(zip(data, identities, answers["unrestricted"], strict=True))
    for i, (z, ids, free) in enumerate(panels):
        groups, tied = ids["repeated"], adjusted.get(i, free)
        assert ids["idx"] == z["idx"] == free["idx"] == tied["idx"] == i
        assert free["identities"] == [] and tied["identities"] == groups
        assert free["subject"] == tied["subject"] == z["subject"]
        assert all(len(v["requests"]) == 5 for v in (free, tied))
        box, keys = Box(z), readout(z)
        for j in range(5):
            p = [int(j == 0 or j == k+1) for k in J]
            assert dot(p, combine(p, box.h)) > dot(p, combine(p, box.e[64:]))
            head = sorted(I, key=lambda k: -dot(keys[k], p))
            a = mask(head)
            box.defined(a)
            for mode, panel in zip(modes, (free, tied), strict=True):
                r = panel["requests"][j]
                assert r["head"] == head and r["p"] == p
                rows = r["results"]
                assert len({u["full"] for u in rows}) == len(rows)
                for u in rows:
                    b = u["full"]
                    assert (a & b).bit_count() == u["hits"]
                    box.defined(b)
                    counts[mode][u["proof"]] += 1
                    if u["proof"] == "span":
                        box.certifies(a, b)
                    else:
                        assert u["proof"] == "adverse"
                        key = (i, j, a, b)
                        proof = tuple(u[k] for k in ("source", "shift", "display",
                                                     "companion_millionths"))
                        if mode == "unrestricted":
                            paired[key] = proof
                            point = box.point(u["source"], p, b)
                            clipped += witnesses(box, groups, p, a, u, point)
                            if groups:
                                print("repeated panel", i, z["subject"], j, a, b, proof)
                        else:
                            assert proof == paired[key]
                assert len({u["proof"] for u in rows}) == 1
                decision = r["outcomes"]
                assert decision["direction"] == (rows[0]["proof"] == "span")
                assert decision["direction"] == free["requests"][j]["outcomes"]["direction"]
                counts[mode].update(decision)

    # The numerical bank enters only after all the information tests.
    pins = read(X/"plans/qwen-pins.json")
    ledger = read(SPAN/"order-measured.json")
    for i, ((z, ids, free), obs) in enumerate(zip(panels, ledger, strict=True)):
        box, groups = Box(z), ids["repeated"]
        g = reference(z, groups, obs, pins)
        bank = [g[k][k] for k in I], [r[64:] for r in g[:64]], [r[64:] for r in g[64:]]
        box.contains(*bank)
        assert len(obs["requests"]) == 5
        for j, trial in enumerate(obs["requests"]):
            r = free["requests"][j]
            actual = measured(g, r["head"], r["p"], trial)
            counts["measured"].update(actual)
            counts["measured"]["raw"] += trial["raw_pass"]
            counts["measured"]["ties"] += trial["distinct"] < 64
            if not actual["direction"]:
                print("measured direction miss", i, z["subject"], j, trial["cosine"])
            for panel in (free, adjusted.get(i, free)):
                q = panel["requests"][j]
                [seen] = [u for u in q["results"] if u["full"] == mask(trial["full"])]
                assert seen["minimum"] <= trial["inversions"] <= seen["maximum"]
                assert all(not q["outcomes"][k] or actual[k] for k in GOALS)
            if r["outcomes"]["direction"]:
                passes.append(trial["cosine"])
            else:
                # Hold the numerical bank's visible entries fixed exactly.
                [seen] = [u for u in r["results"] if u["full"] == mask(trial["full"])]
                assert seen["source"] == "original"
                witnesses(box, groups, r["p"], mask(r["head"]), seen, bank)
                fixed += 1
                if groups:
                    print("repeated panel measured", i, j, trial["cosine"])
        del g
    assert len(paired) == 44 and clipped == 11 and fixed == 24
    print("paired", len(paired), dict(Counter(w[0] for w in paired.values())))
    print("clipped", clipped, "maximum display", max(w[2] for w in paired.values()),
          "minimum companion millionths", min(w[3] for w in paired.values()))
    print("minimum measured cosine on unrestricted guarantees", min(passes))
    print("paired again at exact numerical bank entries", fixed)
    for k, count in counts.items():
        print(k, dict(sorted(count.items())))
    assert [counts["measured"][k] for k in GOALS] == [130, 126, 42, 128]
    for k, n in zip(modes, (1097, 111)):
        assert [counts[k][g] for g in ("span", "adverse", "direction")] == [n, 44, 106]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
