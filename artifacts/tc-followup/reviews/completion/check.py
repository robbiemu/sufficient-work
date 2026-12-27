"""Independent verification of the held fixed-set certificates, using the standard library."""
from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]
SELECT = ROOT / "artifacts/tc-followup/selection"
GROUPS = ["head", "embedding", "final"] + [
    f"{branch}{block}" for block in range(6) for branch in ("attn", "mlp")
]
PROXY = {"head", "attn4", "attn5"}
E = F(1, 1024)
RHO = F(4, 5)
K = 1 - RHO**2
GRID = 2**36


def inner(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def weighted(coefficients, rows):
    return tuple(inner(coefficients, column) for column in zip(*rows, strict=True))


def sqrt_pair(value, scale):
    assert value >= 0
    num, den = value.as_integer_ratio()
    bottom = isqrt(num*scale**2 // den)
    top = bottom + (bottom**2*den != num*scale**2)
    assert bottom**2*den <= num*scale**2 <= top**2*den
    return F(bottom, scale), F(top, scale)


def receipt_roots(value):
    extra = max(0, (value.denominator.bit_length() - value.numerator.bit_length() + 1)//2)
    return sqrt_pair(value, 2**(40+extra))


def grams(chunks):
    # Treat each rounded entry of the published block sum as the exact box center.
    sums = [0.] * (68*69//2)
    for block in chunks:
        sums = [a+b for a, b in zip(sums, block, strict=True)]
    ratios = [x.as_integer_ratio() for x in sums]
    scale = max(den for _, den in ratios)
    packed = iter(num*(scale//den) for num, den in ratios)
    table = [[0]*68 for _ in range(68)]
    for i in range(68):
        for j in range(i, 68):
            table[i][j] = table[j][i] = next(packed)
    return table, scale


def positive_definite(table):
    # Symmetric Bareiss elimination. Successive pivots are the leading principal minors.
    m = [row[:] for row in table]
    previous = 1
    for k in range(len(m)):
        pivot = m[k][k]
        assert pivot > 0
        for i in range(k+1, len(m)):
            factor = m[k][i]
            for j in range(i, len(m)):
                m[i][j], remainder = divmod(pivot*m[i][j] - factor*m[k][j], previous)
                assert remainder == 0
        previous = pivot


def table_sum(left, right):
    a, s = left
    b, t = right
    den = max(s, t)
    return [[x*(den//s) + y*(den//t) for x, y in zip(row, col, strict=True)]
            for row, col in zip(a, b, strict=True)], den


def ranking(table, query_count):
    assert sum(sum(row[64:64+query_count]) for row in table[64:64+query_count]) > 0
    keys = []
    for i, row in enumerate(table[:64]):
        num = sum(row[64:64+query_count])
        assert row[i] > 0
        keys.append(F(num*abs(num), row[i]))
    order = sorted(range(64), key=lambda i: (-keys[i], i))
    return order[:16], 64-len(set(keys)), int(keys[order[15]] == keys[order[16]])


def weights(winners):
    return tuple(F(3, 4) if i in winners else F(-1, 4) for i in range(64))


def update_moments(gram, c, d):
    m, den = gram
    left = tuple(int(4*t) for t in c)
    right = tuple(int(4*t) for t in d)
    mc = tuple(inner(left, row[:64]) for row in m[:64])
    md = tuple(inner(right, row[:64]) for row in m[:64])
    return tuple(F(v, 16*den) for v in (inner(left, mc), inner(right, md), inner(left, md)))


def meets_target(moment):
    x, y, z = moment
    assert min(x, y) > 0
    return z >= 0 and 25*z*z >= 16*x*y


def inverse(h):
    rows = [list(row) + [F(i == j) for j in range(4)] for i, row in enumerate(h)]
    for j in range(4):
        pivot = rows[j][j]
        assert pivot > 0
        rows[j] = [x/pivot for x in rows[j]]
        for i in range(4):
            if i != j:
                factor = rows[i][j]
                rows[i] = [x-factor*y for x, y in zip(rows[i], rows[j], strict=True)]
    return tuple(tuple(row[4:]) for row in rows)


class Observations:
    def __init__(self, gram):
        m, s = gram
        self.h = tuple(tuple(F(t, s) for t in row[64:]) for row in m[64:])
        self.d = tuple(tuple(F(t, s) for t in row[64:]) for row in m[:64])
        self.n = tuple(F(m[i][i], s) for i in range(64))
        self.fit()
        diag = [self.h[j][j] for j in range(4)]
        self.dot_error = [[E*receipt_roots(n*t)[1] for t in diag] for n in self.n]
        self.gram_error = [[E*receipt_roots(s*t)[1] for t in diag] for s in diag]

    def fit(self):
        inv = inverse(self.h)
        self.exact = tuple(weighted(dot, inv) for dot in self.d)
        assert all(weighted(w, self.h) == row for row, w in zip(self.d, self.exact, strict=True))
        self.residual2 = tuple(n - inner(row, w) for n, row, w in
                               zip(self.n, self.d, self.exact, strict=True))
        assert min(self.residual2) >= 0
        self.lo, self.hi = map(tuple, zip(*(receipt_roots(t) for t in self.residual2), strict=True))
        self.rounded = tuple(tuple(F(round(GRID*t), GRID) for t in row) for row in self.exact)

    def projections(self, c, d, given):
        cx, dy = weighted(c, self.d), weighted(d, self.d)
        vx, vy = weighted(c, self.exact), weighted(d, self.exact)
        return tuple(a+b for a, b in zip((inner(cx,vx), inner(dy,vy), inner(cx,vy)), given,
                                         strict=True))


class SpanBounds:
    """Reconstruct the earlier projected-sum / residual-difference baseline."""
    def __init__(self, obs, tolerance):
        self.obs = obs
        small = max(t.denominator.bit_length()-abs(t.numerator).bit_length()
                    for row in obs.exact for t in row if t)
        unit = 2**(32+max(0,small))
        self.fits = [tuple(F(round(unit*t),unit) for t in row) for row in obs.exact]
        self.de = [[x*tolerance/E for x in row] for row in obs.dot_error]
        self.ge = [[x*tolerance/E for x in row] for row in obs.gram_error]
        self.raw = [receipt_roots((1+tolerance)*n)[1] for n in obs.n]
        self.residual = []
        for i, row in enumerate(self.fits):
            mag = tuple(map(abs,row))
            radius2 = ((1+tolerance)*obs.n[i] - 2*inner(row,obs.d[i])
                       + inner(row,weighted(row,obs.h)) + 2*inner(mag,self.de[i])
                       + inner(mag,weighted(mag,self.ge)))
            self.residual.append(receipt_roots(radius2)[1])

    def decide(self, c, d):
        total = tuple(x+y for x,y in zip(c,d,strict=True))
        change = tuple(x-y for x,y in zip(c,d,strict=True))
        dsum, esum = weighted(total,self.obs.d), weighted(map_abs(total),self.de)
        norms = [self.obs.h[j][j]+self.ge[j][j] for j in range(4)]
        single = max(max(0,abs(dj)-ej)**2/nj for dj,ej,nj in zip(dsum,esum,norms,strict=True))
        t = weighted(total,self.fits)
        denominator = inner(t,weighted(t,self.obs.h))+inner(map_abs(t),weighted(map_abs(t),self.ge))
        span = single
        if denominator > 0:
            numerator = max(0,abs(inner(t,dsum))-inner(map_abs(t),esum))
            span = max(span,numerator**2/denominator)
        a = weighted(change,self.fits)
        raw = inner(map_abs(change),self.raw)**2
        residual = (inner(map_abs(change),self.residual)**2 + 2*inner(a,weighted(change,self.obs.d))
                    - inner(a,weighted(a,self.obs.h)) + 2*inner(map_abs(a),weighted(map_abs(change),self.de))
                    + inner(map_abs(a),weighted(map_abs(a),self.ge)))
        return dict(single_raw=single > 9*raw, span_raw=span > 9*raw,
                    span_residual=span > 9*min(raw,residual))


def map_abs(row):
    return tuple(map(abs,row))


def affine_lower(obs, given, c, d, lam):
    alpha, beta = 1-RHO*lam, 1-RHO/lam
    a = alpha+beta
    assert a > 0
    coeff = tuple(alpha*c_i+beta*d_i for c_i, d_i in zip(c, d, strict=True))
    delta = tuple(c_i-d_i for c_i, d_i in zip(c, d, strict=True))
    switched = [i for i, val in enumerate(delta) if val]
    assert all(abs(delta[i]) == 1 for i in switched)
    u = weighted(coeff, obs.rounded)
    v = weighted(delta, obs.rounded)
    length = {i: max(obs.hi[i], F(1, GRID)) for i in switched}
    total = sum(length.values())
    mu = {i: F(-((-GRID*total)//length[i]), GRID) for i in switched}
    assert sum(1/mu[i] for i in switched) <= 1

    # First evaluate both square inequalities at the center of the box.
    h_u, h_v = weighted(u, obs.h), weighted(v, obs.h)
    sum_lower = 2*inner(u, weighted(coeff, obs.d)) - inner(u, h_u)
    error2 = {i: obs.n[i] - 2*inner(obs.rounded[i], obs.d[i])
              + inner(obs.rounded[i], weighted(obs.rounded[i], obs.h)) for i in switched}
    difference_upper = (sum(mu[i]*error2[i] for i in switched)
                        + 2*inner(v, weighted(delta, obs.d)) - inner(v, h_v))
    x, y, z = given
    center = a*(2*z-RHO*(lam*x+y/lam)) + sum_lower - K*difference_upper

    # Price each shared observation once at the sign of its total coefficient.
    budget = K*sum(mu[i]*E*obs.n[i] for i in switched)
    for i in range(64):
        for j in range(4):
            slope = coeff[i]*u[j] - K*delta[i]*v[j]
            if i in mu:
                slope += K*mu[i]*obs.rounded[i][j]
            budget += 2*abs(slope)*obs.dot_error[i][j]
    for j in range(4):
        for k in range(4):
            slope = -u[j]*u[k] + K*(v[j]*v[k] - sum(
                mu[i]*obs.rounded[i][j]*obs.rounded[i][k] for i in switched))
            budget += abs(slope)*obs.gram_error[j][k]
    return center-budget


def interval_square_min(low, high):
    assert low <= high
    return 0 if low <= 0 <= high else min(low**2, high**2)


def inspect_pair(obs, given, c, d, receipt):
    x, y, z = obs.projections(c, d, given)
    assert min(x, y) > 0
    plus = [i for i in range(64) if c[i] > d[i]]
    minus = [i for i in range(64) if c[i] < d[i]]
    same = [i for i in range(64) if c[i] == d[i]]
    common_lo = sum(abs(c[i])*obs.lo[i] for i in same)
    common_hi = sum(abs(c[i])*obs.hi[i] for i in same)
    inner_hi = max([F(0)]+[abs(c[i])*(obs.hi[i]+obs.lo[i])-common_lo for i in same])
    exact = receipt["exact"]
    assert inner_hi == 0 and exact["L_zero"]
    lam = F(exact["scalar"])
    a, b = 1-RHO*lam, 1-RHO/lam
    difference = sum(obs.hi[i] for i in plus+minus)
    v, w = sum(obs.hi[i] for i in plus), sum(obs.hi[i] for i in minus)
    assert a+b > 0
    h_star = -((3*a-b)*v-(3*b-a)*w)/(4*(a+b))
    assert abs(h_star) <= common_hi
    small_v, small_w = sum(obs.lo[i] for i in plus), sum(obs.lo[i] for i in minus)
    assert max(abs(((3*a-b)*v0-(3*b-a)*w0)/(4*(a+b)))
               for v0 in (small_v,v) for w0 in (small_w,w)) <= common_lo
    linear = 2*z-RHO*(lam*x+y/lam) - K*difference**2/(a+b)
    assert float(linear) == exact["margin_lb"]

    upper_cosine = None
    if linear >= 0:
        state = "guaranteed"
    else:
        assert "common" in exact
        h = F(exact["common"])
        assert inner_hi <= abs(h) <= common_lo
        v0, w0 = sum(obs.lo[i] for i in plus), sum(obs.lo[i] for i in minus)
        ix = (h+(3*v0+w0)/4, h+(3*v+w)/4)
        iy = (h-(v+3*w)/4, h-(v0+3*w0)/4)
        x_min = x+interval_square_min(*ix)
        y_min = y+interval_square_min(*iy)
        z_max = z+max(px*py for px in ix for py in iy)
        assert z_max < 0 or z_max**2 < RHO**2*x_min*y_min
        upper_cosine = sqrt_pair(max(0,z_max)**2/(x_min*y_min), 1_000_000)[1]
        state = "adverse"
    assert state == exact["answer"]

    trials = dict.fromkeys([max(F(501,1000), min(F(1999,1000), lam)), F(1)])
    box = "adverse" if state == "adverse" else "unknown"
    for t in trials:
        bound = affine_lower(obs, given, c, d, t)
        if bound > 0:
            assert state != "adverse"
            assert t == F(receipt["trial"]) and float(bound) == receipt["bound"]
            box = "guaranteed"
            break
    assert receipt["box"] == box
    return state, box, upper_cosine


def main():
    result = json.loads((SELECT/"results/paid.json").read_bytes())
    manifest = {key: digest for digest, key in (line.split() for line in
                (SELECT/"primary.sha256").read_text().splitlines())}
    counts, ties = Counter(), Counter()
    adverse, unresolved, failures = [], [], []
    ledger = []
    files = 0
    for family in ("challenge", "easy", "hellaswag", "openbook"):
        for index in range(2, 8):
            for loss in ("letter", "text"):
                subject = f"{family}{index}"
                path = SELECT/"grams"/f"{subject}-{loss}.json.gz"
                data = path.read_bytes()
                assert sha256(data).hexdigest() == manifest[str(path.relative_to(ROOT))]
                raw = json.loads(gzip.decompress(data))
                assert raw["key"] == subject and raw["loss"] == loss
                assert raw["ids"] == list(range(68)) and raw["groups"] == GROUPS
                group = dict(zip(raw["groups"], raw["grams"], strict=True))
                whole = grams(group.values())
                visible = grams(values for name, values in group.items() if name in PROXY)
                rest = grams(values for name, values in group.items() if name not in PROXY)
                for table, _ in (whole, visible, rest):
                    positive_definite(table)
                combined = table_sum(visible, rest)
                core, split = Observations(whole), Observations(rest)
                baseline = {str(e):SpanBounds(core,e) for e in (F(0),E)}
                files += 1
                for query, columns in (("single",1),("average",4)):
                    key = f"{subject}-{loss}-attention-{query}"
                    row = result["rows"][key]
                    a, rep_a, cut_a = ranking(visible[0], columns)
                    b, rep_b, cut_b = ranking(whole[0], columns)
                    assert a == row["head"] and b == row["full"] == ranking(combined[0], columns)[0]
                    ties["any proxy"] += rep_a
                    ties["any full"] += rep_b
                    ties["cutoff proxy"] += cut_a
                    ties["cutoff full"] += cut_b
                    c, d = weights(a), weights(b)
                    actual = update_moments(whole, c, d)
                    good = meets_target(actual)
                    assert good == row["good"] == meets_target(update_moments(combined, c, d))
                    if not good:
                        failures.append(key)
                    counts[query,"reference","good"] += good
                    counts[query,"reference","total"] += 1
                    given = update_moments(visible, c, d)
                    states = []
                    for name, obs, fixed in (("core",core,(0,0,0)),("split",split,given)):
                        exact, box, upper = inspect_pair(obs, fixed, c, d, row[name])
                        assert good or "guaranteed" not in (exact, box)
                        counts[query,name+" exact",exact] += 1
                        counts[query,name+" box",box] += 1
                        states.extend([exact,box])
                        if upper is not None:
                            adverse.append((key,name,upper,good))
                        if box == "unknown":
                            unresolved.append((key,name))
                    for error, old in baseline.items():
                        earlier = old.decide(c,d)
                        assert earlier == row["review"][error]
                        corresponding = states[0] if error == "0" else states[1]
                        assert earlier["span_residual"] == (corresponding == "guaranteed")
                        for name, approved in earlier.items():
                            counts[query,error,name] += approved
                    ledger.append(" ".join([key, str(int(good)), *states]))
    print(f"{files} pinned held tables, {files*3} positive-definite 68x68 matrices")
    print("query        actual   core exact G/A/U   core box G/A/U   split exact G/A/U   split box G/A/U")
    for query in ("single", "average"):
        summary = result["summary"][f"held-attention-{query}"]
        n, g = counts[query,"reference","total"], counts[query,"reference","good"]
        assert (n,g) == (summary["n"],summary["good"])
        fields = []
        for variant in ("core exact", "core box", "split exact", "split box"):
            values = {s:counts[query,variant,s] for s in ("guaranteed", "adverse", "unknown")}
            assert values == summary[variant.replace(" ", "_")]
            fields.append("/".join(map(str,values.values())))
        print(query, f"{g}/{n}", *fields)
    print("prior single/raw, span/raw, span/residual approvals")
    for query in ("single","average"):
        summary = result["summary"][f"held-attention-{query}"]
        for error in ("0","1/1024"):
            values = [counts[query,error,name] for name in ("single_raw","span_raw","span_residual")]
            assert values == [summary[name+"_"+error] for name in ("single_raw","span_raw","span_residual")]
            print(query,error,*values)
        assert summary["correct_box_union"] == counts[query,"1/1024","span_residual"]
    print("signed-square ties", dict(sorted(ties.items())))
    print("measured failures", *failures)
    print("unknown under the two tried affine supports", *unresolved)
    print("adverse center completions, upper cosine rounded up to 0.000001, measured target")
    for key, name, upper, good in adverse:
        print(key,name,f"{float(upper):.6f}","met" if good else "missed")
    print("sorted ledger sha256", sha256(("\n".join(sorted(ledger))+"\n").encode()).hexdigest())


if __name__ == "__main__":
    assert __debug__
    main()
