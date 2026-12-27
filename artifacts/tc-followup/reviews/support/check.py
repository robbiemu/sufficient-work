"""Two retained requests, aggregate accounting and exact contract boundaries."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json
from math import ceil, isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parents[2]
SELECTION = HERE / "selection"
sys.path.insert(0, str(SELECTION))
import paid
import screen

E, K, RHO = Q(1, 1024), Q(9, 25), Q(4, 5)
BANK = range(64, 68)
IDS = range(64)
UPPER = tuple(combinations_with_replacement(range(68), 2))
OBS = tuple((i, j) for i, j in UPPER if i == j or j >= 64)
ZERO = dict.fromkeys(UPPER, Q())


def pair(coeff, matrix, keys=UPPER):
    return sum((1 if i == j else 2)*coeff[i, j]*matrix[i, j]
               for i, j in keys if coeff[i, j])


def outer(vector):
    return {(i, j): vector[i]*vector[j] for i, j in UPPER}


def plus(a, b, scale=1):
    return {k: a[k] + scale*b[k] for k in UPPER}


def moments(m, c, d):
    # Start with the actual centered means, then convert to the test scale.
    x, y = [[v/16 for v in w] for w in (c, d)]
    def inner(u, v):
        return 256*sum(m[i, j]*(u[i]*v[j] + (i != j)*u[j]*v[i])
                       for i, j in UPPER if j < 64 and m[i, j])
    return inner(x, x), inner(y, y), inner(x, y)


def panel(m):
    return screen.Gram([[m[i, j] for j in BANK] for i in IDS],
                       [m[i, i] for i in IDS],
                       [[m[min(i, j), max(i, j)] for i in BANK] for j in BANK], E)


def coefficients(obs, c, d, lam):
    # Construct the PSD gap D directly by adding rank-one terms.
    a, b = 1-RHO*lam, 1-RHO/lam
    assert a+b > 0 and obs.ok
    s = [a*u + b*v for u, v in zip(c, d, strict=True)]
    z = [u-v for u, v in zip(c, d, strict=True)]
    def extend(v):
        return v + [-sum(v[i]*obs.w[i][j] for i in IDS) for j in range(4)]
    jmat = plus(outer(s+[0]*4), outer(z+[0]*4), -K)
    gap = plus(outer(extend(s)), outer(extend(z)), -K)
    grid = 2**36
    lengths = {i: max(obs.hi[i], Q(1, grid)) for i in IDS if z[i]}
    mu = {i: Q(ceil(grid*sum(lengths.values())/length), grid)
          for i, length in lengths.items()}
    assert sum(z[i]**2/w for i, w in mu.items()) <= 1
    for i, weight in mu.items():
        r = {i: Q(1), **{j: -obs.w[i][j-64] for j in BANK}}
        for p, q in combinations_with_replacement(r, 2):
            gap[p, q] += K*weight*r[p]*r[q]
    ell = plus(jmat, gap, -1)
    assert all(not ell[i, j] for i, j in UPPER if i < j < 64)
    assert all(gap[i, i] >= 0 for i in range(68))
    return jmat, ell, gap, s, z


def legacy(m, visible, obs, c, d, lam):
    x, y, z = triple = moments(visible, c, d)
    jmat, ell, gap, _, _ = coefficients(obs, c, d, lam)
    scale = 2-RHO*(lam+1/lam)
    assert pair(jmat, visible) == scale*(2*z-RHO*(lam*x+y/lam))
    # Choose one corner per unique measured entry. Both copies move together.
    corner = {}
    for i, j in OBS:
        radius = E*m[i, i] if j < 64 else obs.errors[i][j-64]
        assert radius >= 0 and radius**2 >= E**2*m[i, i]*m[j, j]
        corner[i, j] = m[i, j] + (-radius if ell[i, j] > 0 else radius)
    out = pair(ell, corner, OBS) + pair(jmat, visible)
    assert out == obs.support(c, d, lam, triple)
    assert out <= pair(jmat, plus(m, visible))
    return out


def upper_sqrt(q):
    x = q*2**128
    n = isqrt(x.numerator // x.denominator)
    return Q(n + (n*n < x), 2**64)


def both(full, vis, witness, c, d):
    # Only O(full) and visible moments enter the trial and certificate.
    full = {k: full[k] for k in OBS}
    delta = {k: full[k] - vis[k] for k in OBS}
    obs = panel(delta)
    jmat, ell, gap, s, z = coefficients(obs, c, d, Q(1))
    roots = [[upper_sqrt(m[i, i]) for i in range(68)] for m in (full, vis)]
    bills = []
    for m, w, r, keys in [(full, ell, roots[0], OBS), (vis, gap, roots[1], UPPER)]:
        bills.append({(i, j): E*abs(w[i, j])*(m[i, i] if i == j else 2*r[i]*r[j])
                      for i, j in keys})
    # Group all candidate off-diagonals by membership class.
    groups = defaultdict(list)
    for i in IDS:
        groups[c[i], d[i]].append(i)
    grouped = Q()
    for a in groups.values():
        for b in groups.values():
            mass = sum(roots[1][i] for i in a)*sum(roots[1][j] for j in b)
            if a is b:
                mass -= sum(roots[1][i]**2 for i in a)
            grouped += E*mass*abs(s[a[0]]*s[b[0]] - K*z[a[0]]*z[b[0]])
    assert grouped == sum(v for (i, j), v in bills[1].items() if i < j < 64)
    x, y, xy = moments(vis, c, d)
    center = (2-2*RHO)*(2*xy-RHO*(x+y)) + pair(ell, delta, OBS)
    assert center == pair(ell, full, OBS) + pair(gap, vis)
    full_bill, vis_bill = map(sum, (b.values() for b in bills))
    lower = center - full_bill - vis_bill
    for i, j in OBS:
        assert (witness[i, j]-full[i, j])**2 <= E**2*full[i, i]*full[j, j]
    assert lower <= pair(jmat, witness)
    return lower, full_bill, vis_bill, grouped


def boundaries():
    first, second = range(16), range(1, 17)
    c, d = screen.weights(first, second)
    bank = ZERO.copy()
    for i in BANK:
        bank[i, i] = Q(1)

    def switch(x):
        return outer([x*((i == 0)-(i == 16)) for i in range(68)])

    # Full-scale error remains even when the observed hidden norm is zero.
    p = outer([Q(64+4*(i == 1)) for i in IDS]+[0]*4)
    f = plus(p, bank)
    actual = plus(f, switch(Q(2)))
    assert moments(actual, c, d) == (13, 13, 5)
    wrong = legacy(bank, p, panel(bank), c, d, Q(1))
    bound, bill, _, _ = both(f, p, actual, c, d)
    assert wrong == Q(36, 25) and bill == Q(144, 25)
    assert wrong - bill == -Q(108, 25) and bound <= wrong - bill
    print("separate remainder", wrong, "full-scale penalty", bill, "true cosine 5/13")

    # The positive and negative signed copies of a common pair can cancel.
    p = ZERO.copy()
    p[1, 1] = p[2, 2] = Q(1)
    p[1, 2] = 2*E-1
    true_p = p.copy()
    true_p[1, 1] = true_p[2, 2] = 1-E
    true_p[1, 2] = E-1
    hidden = plus(bank, switch(Q(1, 256)))
    f, actual = plus(p, hidden), plus(true_p, hidden)
    for i, j in UPPER:
        assert (true_p[i, j]-p[i, j])**2 <= E**2*p[i, i]*p[j, j]
    bound, _, bill, off = both(f, p, actual, c, d)
    x, y, z = moments(actual, c, d)
    assert x == y == -z > 0 and bill == 2*off == Q(9, 25)*E
    assert bound < 0 < bound + off/2
    print("symmetric penalty", bill, "correct", bound, "half off-diagonal", bound + off/2,
          "true cosine -1")


def audit_request(rows, idx, query):
    key = f"openbook{idx}-text"
    row = rows[f"{key}-attention-{query}"]
    _, g = paid.p.read(SELECTION / "grams" / f"{key}.json.gz")
    parts = [0, 11, 13]
    assert [paid.p.GROUPS[i] for i in parts] == ["head", "attn4", "attn5"]
    tables = [paid.positive(v) for v in
              (g.sum(0), g[parts].sum(0), g[[i for i in range(15) if i not in parts]].sum(0))]
    f, p, h = [{k: Q(m[k], den) for k in UPPER} for m, den in tables]
    union = plus(p, h)
    assert any(union[k] != f[k] for k in OBS)
    def top(m):
        def score(i):
            v = sum(m[i, j] for j in ([64] if query == "single" else BANK))
            return -v*abs(v)/m[i, i], i
        return sorted(IDS, key=score)[:16]
    first, second = top(p), top(f)
    assert first == row["head"] and second == top(union) == row["full"]
    c, d = screen.weights(first, second)
    for m in (f, union):
        x, y, z = moments(m, c, d)
        assert x > 0 and y > 0 and (z >= 0 and 25*z*z >= 16*x*y) == row["good"]
    proj = moments(p, c, d)
    assert paid.moments(*tables[1], (c, d)) == proj
    for name, m, vis in [("core", f, ZERO), ("split", h, p)]:
        obs = panel(m)
        out = obs.decide(first, second, moments(vis, c, d))
        assert out == row[name]
        trials = [Q(out["exact"]["scalar"]), Q(1)]
        assert all(Q(1, 2) < q < 2 for q in trials)
        bounds = [legacy(m, vis, obs, c, d, q) for q in dict.fromkeys(trials)]
        assert (max(bounds) > 0) == (out["box"] == "guaranteed")
        if "bound" in out:
            assert out["bound"] == float(next(q for q in bounds if q > 0))
    value, full, visible, _ = both(f, p, union, c, d)
    assert (value > 0) == row["good"] == (idx == 3)
    print(key, query, "core", row["core"]["box"], "split", row["split"]["box"],
          "joint lower, full and visible bills", *(f"{float(a):.6f}" for a in (value, full, visible)))


def aggregate():
    results = SELECTION / "results"
    data = json.loads((results / "paid.json").read_text())
    rows = data["rows"]
    assert len(rows) == 256 and len(data["summary"]) == 8
    for key, row in rows.items():
        assert (row["actual"]["cos"] >= .8) == row["good"]
        for name in ["core", "split"]:
            assert row[name]["box"] != "guaranteed" or row["good"]
    for key, result in sorted(data["summary"].items()):
        group, proxy, query = key.split("-")
        subset = [r for k, r in rows.items() if k.endswith(f"-{proxy}-{query}")
                  and (group == "all" or k.split("-")[0][-1] in "234567")]
        assert len(subset) == result["n"] and sum(r["good"] for r in subset) == result["good"]
        labels = []
        for name in ["core", "split"]:
            counts = Counter(r[name]["box"] for r in subset)
            assert counts == Counter(result[name+"_box"])
            labels.append("/".join(str(counts[k]) for k in ("guaranteed", "adverse", "unknown")))
        print(key, "n", len(subset), "good", result["good"], "core, split", *labels)
    clocks = json.loads((results / "paid-clock.json").read_text())
    total = clocks.pop("total")
    assert min(clocks.values()) > 0 and sum(clocks.values()) < total
    categories = ("main", "block", "review_", "read", "positive")
    assert all(k.startswith(categories) for k in clocks)
    print("main, block, review, read, positive",
          *(f"{sum(t for k, t in clocks.items() if k.startswith(a)):.6f}" for a in categories))
    print("archived seconds", round(total, 6), "categorized", round(sum(clocks.values()), 6),
          "uncategorized", round(total-sum(clocks.values()), 6))
    return rows


assert __debug__ and len(UPPER) == 2346 and len(OBS) == 330
boundaries()
saved = aggregate()
audit_request(saved, 3, "single")
audit_request(saved, 7, "average")
