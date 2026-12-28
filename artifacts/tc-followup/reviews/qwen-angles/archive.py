"""Replay the archived choices and uncertainty tests without the fresh angle labels."""
from fractions import Fraction as F
from math import isqrt, sqrt

from moments import adjugate, determinant, dot, vector

E = F(1, 1024)


def sym(g):
    return [[(F(x)+F(g[j][i]))/2 for j, x in enumerate(row)] for i, row in enumerate(g)]


def mask(ids):
    return sum(1 << i for i in ids)


def choose(values):
    return sorted(range(64), key=lambda i: (values[i], -i), reverse=True)[:16]


def fresh(m, j, t):
    # Signed squares remove the row square roots. Both common normalizers cancel.
    u, v = t.denominator-t.numerator, 4*t.numerator
    scores = []
    for i, row in enumerate(m[:64]):
        w = u*sum(row[64:])+v*row[64+j]
        scores.append(F(w*abs(w), row[i]))
    return choose(scores)


def normalized(dots, norms):
    keys = [[F(x/sqrt(n)) for x in row] for n, row in zip(norms, dots, strict=True)]
    scale = max(x.denominator for row in keys for x in row)
    return [[int(x*scale) for x in row] for row in keys]


def paths(old, new, tables, counts):
    seen = set()
    recomputed = []
    for k, mode in enumerate(("head", "full")):
        table = old["tables"][k]
        assert table == normalized(old["d"][mode], old["n"][mode])
        m, scale = tables[k]
        recomputed.append(normalized([[x/scale for x in row[64:]] for row in m[:64]],
                                      [m[i][i]/scale for i in range(64)]))
        for q, t, i in (("single", F(1), 1), ("average", F(0), 4)):
            r = new["top"][mode+"-"+q]
            assert r["reference"] == fresh(m, 0, t)
            assert mask(r["archived"]) == mask(r["reference"]) == old["sets"][i+k]
            assert r["agreement"] == 16
        if old["idx"] == 23:
            # Interior witness on ray zero. Both orders have strict cutoffs.
            for tab in (table, recomputed[k]):
                values = [36*sum(row)+47*row[0] for row in tab]
                assert len(set(values)) == 64
                assert choose(values) == fresh(m, 0, F(47, 191))
                assert mask(choose(values)) == (1243097023054938181, 1387209977738924071)[k]
    for j, path in enumerate(old["paths"]):
        counts["runs"] += len(path)
        events = {(F(t), after): tuple(pair) for t, after, pair in path}
        assert len(events) == len(path) and list(events) == sorted(events)
        assert (F(0), False) in events and (F(1), True) not in events
        lines = [[(sum(row), 4*row[j]-sum(row)) for row in table] for table in old["tables"]]
        state = None
        for t in sorted({z for z, _ in events} | {F(1)}):
            assert 0 <= t <= 1
            # Check each endpoint and both one-sided limits. All in-vs-out
            # differences are affine, so the open intervals are covered too.
            for side in (-1, 0, 1):
                if (t == 0 and side == -1) or (t == 1 and side == 1):
                    continue
                winners = tuple(mask(choose([(x*t.denominator+y*t.numerator, side*y)
                                             for x, y in block])) for block in lines)
                if side >= 0 and (t, side == 1) in events:
                    assert winners != state
                    state = events[t, side == 1]
                assert winners == state
                seen.add(f"{state[0]}-{state[1]}")
                if side == 0:
                    u, v = t.denominator-t.numerator, 4*t.numerator
                    now = tuple(mask(choose([u*sum(row)+v*row[j] for row in tab]))
                                for tab in recomputed)
                    label = "endpoints" if t in (0, 1) else "knots"
                    counts[label] += 1
                    counts[label+"_changed"] += now != winners
    assert seen == old["entries"].keys() == new["records"].keys()


def membership_span(masks):
    """Integer elimination on the old indicators, including the pool."""
    basis = {}

    def reduce(mask):
        v = [(mask >> i) & 1 for i in range(64)]
        for i in sorted(basis):
            if v[i]:
                w = basis[i]
                v = [w[i]*x-v[i]*y for x, y in zip(v, w)]
        return v

    for s in masks:
        v = reduce(s)
        if any(v):
            basis[next(i for i, x in enumerate(v) if x)] = v
    return lambda m: not any(reduce(m))


def envelopes(old, new, mode, m, scale):
    n, h = list(map(F, old["n"][mode])), sym(old["H"][mode])
    diag = n+[h[i][i] for i in range(4)]
    assert min(diag) > 0
    errors = {"rows": [], "dots": [], "bank": []}
    for i, x in enumerate(diag):
        if i < 64:
            errors["rows"].append((F(m[i][i], scale)/x-1)**2)
        for j in range(max(i, 64), 68):
            ref = F(old["d"][mode][i][j-64]) if i < 64 else h[i-64][j-64]
            err = (F(m[i][j], scale)-ref)**2/(x*diag[j])
            errors["dots" if i < 64 else "bank"].append(err)
    rec = new["envelope"][mode]
    assert rec["fits"] and rec["tested"] == sum(map(len, errors.values())) == 330
    values = {}
    for key, v in errors.items():
        assert max(v) <= E*E
        values[mode+"_"+key] = sqrt(max(v))
        assert abs(rec[key]-sqrt(max(v))) < 1e-28
    return values


def center(g, i, j):
    def term(k, l):
        return g[k][l]+g[0][0]-g[0][k]-g[0][l]
    return term(i, i), term(j, j), term(i, j)


def anchors(old, new, m, scale):
    v = [[i for i in range(64) if s >> i & 1] for s in old["sets"]]
    assert v[0] == list(range(64)) and len(v) == 8
    current = [[F(sum(m[i][j] for i in a for j in b), scale*len(a)*len(b))
                for a in v] for b in v]
    g = sym(old["gram"])
    assert min(g[i][i] for i in range(8)) > 0
    err = max((current[i][j]-g[i][j])**2/(g[i][i]*g[j][j])
              for i in range(8) for j in range(i+1))
    x, y, z = center(g, 4, 5)
    assert x > 0 and y > 0
    ratios = [abs(a-b)/d for a, b, d in zip(center(current, 4, 5), (x, y, z), (x, y, (x+y)/2))]
    ref = new["means"]
    assert ref["fits"] and ref["means_fit"] and err <= E*E and max(ratios) <= E
    assert ref["anchor"] == list(map(float, ratios)) and abs(ref["means"]-sqrt(err)) < 1e-27
    return dict(means=sqrt(err), anchor=float(max(ratios)))


def upper(x):
    assert x >= 0
    return F(1+isqrt((x.numerator << 144)//x.denominator), 1 << 72)


def screen(old):
    # Refit on independent 72-bit grids. No fresh-table values enter this check.
    h = sym(old["H"]["full"])
    base = [i for i, row in enumerate(h) if row not in h[:i]]
    g = [[h[i][j] for j in base] for i in base]
    d, adj = determinant(g), adjugate(g)
    assert d > 0
    diag = [h[i][i] for i in range(4)]
    J = [[E*upper(x*y) for x in diag] for y in diag]

    def quad(v):
        return sum(x*y*h[i][j] for i, x in enumerate(v) for j, y in enumerate(v))

    def slack(v):
        return sum(abs(x*y)*J[i][j] for i, x in enumerate(v) for j, y in enumerate(v))

    rows = []
    for ni, row in zip(old["n"]["full"], old["d"]["full"]):
        n, v = F(ni), list(map(F, row))
        w = [F(0)]*4
        e = [E*upper(n*q) for q in diag]
        for i, r in zip(base, adj):
            w[i] = F(round((1 << 72)*dot(r, [v[j] for j in base])/d), 1 << 72)
        r2 = (1+E)*n-2*dot(w, v)+quad(w)+2*dot(map(abs, w), e)+slack(w)
        rows.append(v+e+w+[upper((1+E)*n), upper(r2)])
    # Integer accumulators for the 64-row sums.
    scale = max(x.denominator for row in rows for x in row)
    cols = list(zip(*[[int(x*scale) for x in row] for row in rows]))

    def decision(a, b):
        c, f = vector(a), vector(b)
        u, z = [i+j for i, j in zip(c, f)], [i-j for i, j in zip(c, f)]
        def terms(t):
            return [F(dot(col, t), scale) for col in cols]
        top, err = terms(u), terms(list(map(abs, u)))
        single = max(max(0, abs(top[i])-err[i+4])**2/(diag[i]+J[i][i]) for i in range(4))
        t = top[8:12]
        lower = max(0, abs(dot(top[:4], t))-dot(err[4:8], map(abs, t)))
        span = max(single, lower**2/(quad(t)+slack(t)) if lower else 0)
        diff, dev = terms(z), terms(list(map(abs, z)))
        w = diff[8:12]
        raw = dev[12]**2
        residual = dev[13]**2+2*dot(diff[:4], w)-quad(w)+2*dot(dev[4:8], map(abs, w))+slack(w)
        assert residual >= 0
        return dict(single_raw=single > 9*raw, span_raw=span > 9*raw,
                    span_residual=span > 9*min(raw, residual))
    return decision
