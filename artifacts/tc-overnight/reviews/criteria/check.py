"""Small exact examples and archived ledgers. Run from the project root."""
import json
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
from statistics import median

if not __debug__:
    raise SystemExit("Enable assertions")
early = Path("artifacts/tc-decision-sprint")
later = Path("artifacts/tc-overnight/reports")


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


manifest = Path(__file__).with_name("inputs.sha256").read_text().splitlines()
for entry in manifest:
    value, name = entry.split("  ")
    assert digest(Path(name)) == value, name
print("Verified input hashes", len(manifest))


@cache
def exp_bounds(delta):
    """Enclose exp(-delta) using 1-x <= exp(-x) <= 1/(1+x)."""
    assert delta >= 0
    unit = 1 << 80
    if delta >= 64:
        return 0, unit >> 64
    x = F(delta, 1 << 28)
    lo = (1-x)*unit // 1
    hi = -((-unit) // (1+x))
    for _ in range(28):
        lo = lo*lo // unit
        hi = -((-hi*hi) // unit)
    return lo, hi


def probabilities(logits):
    high = max(logits)
    a, b = zip(*(exp_bounds(high-t) for t in logits))
    return [(F(x, sum(b)), F(y, sum(a))) for x, y in zip(a, b)]


def gradient_flag(head, u, z, label, expected=None):
    # Compute p.q - q_label - p_target + [label=target] at feature dot 1.
    p = probabilities([a+b*u+c*(u*u+z) for a, b, c in head])
    q = probabilities([a for a, b, c in head])
    lo, hi = [sum(x[i]*y[i] for x, y in zip(p, q))
              - q[label][1-i] - p[0][1-i] + (label == 0) for i in range(2)]
    gap = F(1, 96) if expected is not None else 0
    assert lo <= hi and (lo > F(1, 4)+gap or hi < F(1, 4)-gap)
    answer = lo > F(1, 4)
    assert expected is None or answer == expected
    return answer


def template():
    t, j = (0, 0, 0), (2, 0, 0)
    eta, offset = F(1, 4096), F(1, 40)
    ordinary = [(4-8*i*i, 16*i-F(3*(i % 2), i), -8) for i in range(1, 17)]
    head = [t, *ordinary, j]
    candidates = [(i+e, e) for i, e in product(range(1, 17), (-eta, 0, eta))]
    candidates += [(1+2*eta, 0), (2, 2*offset)]
    flags, exact = [], []
    for u, z in candidates:
        choices = [s for s in range(1, 17) if abs(u-s) <= eta and abs(z) <= offset]
        if choices:
            assert len(choices) == 1
            flags.append(gradient_flag(head, u, z, 1, bool(choices[0] % 2)))
        else:
            exact.append(gradient_flag(head, u, z, 1))
    assert exact == [True, False]
    k, m, f = len(head), len(candidates), len(exact)
    counts = dict(early_yes=sum(flags), early_no=len(flags)-sum(flags),
                  validation_rows=k, guards=m, setup_entries=3*k,
                  exact_scores=f, candidate_products=f*k, baseline_candidate_products=m*k)
    assert counts == json.loads((early/"t-template.json").read_text())["mixed"]
    edge = [t, (F(-15, 4), 13, -8), ordinary[1], j]
    for i, e, z, label in product((1, 2), (-eta, eta), (-offset, offset), range(4)):
        gradient_flag(edge, i+e, z, label, label == 0 or (label in (1, 2) and i == 1))
    # Stale validity bit when the coefficient in row 2 changes.
    assert not gradient_flag([t, *ordinary[:2], j], 2, 0, 1)
    assert gradient_flag([t, ordinary[0], (-28, F(61, 2), -8), j], 2, 0, 1)
    # Flat four-class head with target label, score exactly (3/4)h.
    assert [F(3, 4)*(F(1, 3)+e) > F(1, 4) for e in (-F(1, 2**100), 0, F(1, 2**100))] == [0, 0, 1]
    print("T mixed early yes/no, exact, candidate products saved", sum(flags),
          len(flags)-sum(flags), f, (m-f)*k)
    print("T closed edges 32, stale bit flips, flat strict tie rejects")


def affine():
    # Both slope signs at each crossing, on a path rescaled to [0,30].
    rows = [(r, -1) for r in range(31)] + [(-r, 1) for r in range(31)] + [(1, 0), (0, 0)]
    order = sorted(range(64), key=lambda i: (F(-rows[i][0], rows[i][1])
                   if rows[i][1] else (-1 if rows[i][0] else 31), rows[i][1]))
    for t in (F(i, 2) for i in range(61)):
        flags = [a+b*t > 0 for a, b in rows]
        oriented = [flags[i] ^ (rows[i][1] < 0) for i in order]
        assert oriented == sorted(oriented, reverse=True)
    worst = 0
    for stop in range(65):
        l, h, probes = 0, 64, 0
        while l < h:
            r = (l+h+1)//2
            if r <= stop:
                l = r
            else:
                h = r-1
            probes += 1
        assert l == stop
        worst = max(worst, probes)
    paths = [p for r in json.loads((later/"paths.json").read_text())["rows"]
             for p in r["cutoff"]["paths"]]
    assert max(p["all_worst"] for p in paths) == worst == 7
    assert len(paths) == 104 and sum(p["grid_direct"] for p in paths) == 104*257*64
    assert sum(p["grid_sorted"] for p in paths) == 160540
    final = json.loads((later/"selection.json").read_text())["rows"]["final"]
    assert len(final) == 26 and all(0 < r["ranking"]["inversions"] <= 504 for r in final)
    assert sum(r["ranking"]["overlap"] < 12 for r in final) == 1
    assert sum(r["gates"]["uniform"]["approve"] for r in final) == 19
    print("T affine tied crossings 31, worst probes", worst, "archived grid probes 160540/1710592")
    print("Diagnostic final Kendall hits 26/26, exact orders 0/26, recall misses 1/26")


template()
affine()


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), F(0))


def calibration(matrix, raw):
    # Independently price all seven codes with the full future suffix minimized.
    d = len(raw)
    y, *discarded = [list(map(F, row)) for row in matrix]
    columns = list(zip(y, *discarded))
    lam = sum(dot(x, x) for x in columns)/(50*d)
    assert lam > 0
    gram = [[dot(x, z)+lam*(i == j) for i, x in enumerate(columns)]
            for j, z in enumerate(columns)]
    # Use the explicit pair sum as an oracle for the linear-time matrix test.
    err = max(abs(gram[j][j]-y[j]**2-1) +
              sum(abs(r[i]*r[j]) for r in discarded for i in range(d) if i != j)
              for j in range(d))
    valid = err <= F(1, 20)
    forms = []
    while gram:
        forms.insert(0, gram)
        pivot = gram[-1][-1]
        assert pivot > 0
        gram = [[v-row[-1]*u/pivot for v, u in zip(row[:-1], gram[-1][:-1])]
                for row in gram[:-1]]
    w = [F(3*x, max(map(abs, raw)) or 1) for x in raw]
    codes, f, stop, visits = [], [], d, []
    for j, h in enumerate(forms):
        def loss(q):
            z = f + [q-w[j]]
            return dot(z, [dot(r, z) for r in h])
        q = min(range(-3, 4), key=lambda t: (loss(t), t % 2))
        true = (loss(-1)-loss(1))/(2*(loss(-1)+loss(1)-2*loss(0)))
        v = dot(y[:j], f)
        c = w[j]-y[j]*v/(1+dot(y[j:], y[j:]))
        r2 = (dot(f, f)+v*v/4)/361
        margin = min(abs(c-F(t, 2)) for t in (-5, -3, -1, 1, 3, 5))
        if valid:
            assert (true-c)**2 <= r2
        if j and (not valid or margin**2 <= r2):
            stop = min(stop, j)
        if j < stop:
            assert min(3, max(-3, round(c))) == q
        visits.append((c, r2, true))
        f.append(q-w[j])
        codes.append(q)
    return err, stop, codes, visits


def one_row():
    total = 0
    for h in (1, 2):
        d = 2*h+1
        unit = 1 << (256*d-1).bit_length()
        r = [[F((-1)**(i*j+j), 1 if i == j else unit) for j in range(d)] for i in range(d)]
        for signs in product((-1, 1), repeat=h):
            y = [v for s in signs for v in (s, 0)] + [1]
            for i, sign in enumerate(signs):
                raw = [0]*d
                raw[2*i], raw[1], raw[-1] = 5, 60, 8
                err, stop, codes, _ = calibration([y]+r, raw)
                assert err <= F(1, 20) and stop == d
                assert codes[-1] == (sign > 0)
                total += d
    eye = [[int(i == j) for i in range(3)] for j in range(3)]
    err, stop, _, visits = calibration([[0, F(3, 2), F(3, 2)]]+eye, [19, 19, 120])
    assert err == F(1, 20) and stop == 1 and visits[1][:2] == (F(19, 40), F(1, 1600))
    assert calibration([[0, 0, 0]]+eye, [1, -3, 6])[1:3] == (1, [0, -2, 3])
    err, stop, codes, visits = calibration([[0, 0], [3, 1]], [1, 4])
    assert err > F(1, 20) and stop == 1 and codes[-1] == 2 and visits[-1][0] == 3
    print("C dense family codes", total, "setup equality passes, clearance equality stops")
    for sign in (-1, 1):
        x = [[1, 0, 1], [1, 0, F(sign, 64)], *eye[1:]]
        err, stop, codes, visits = calibration(x, [125, 1500, 188])
        c, r2, exact = visits[-1]
        assert err <= F(1, 20) and stop == 2 and (c, r2) == (F(501, 1000), F(5, 23104))
        assert codes == [0, 3, (sign+1)//2]
        print("C collision sign, proxy, full last score, bank", sign, c, exact, codes)


def costs():
    logs = [json.loads(s) for s in (early/"c-row-bench.jsonl").read_text().splitlines()]
    assert [r["d"] for r in logs] == [63, 255, 511, 1023]
    assert sum(r["outputs"]*r["d"] for r in logs) == 29632
    assert sum(r["direct_misses"] for r in logs) == 35
    for r in logs:
        assert r["seed"] == 18029 and r["n"] == r["d"]+1 and r["outputs"] == 16
        assert all(digest(Path("scripts")/name) == h for name, h in r["sources"].items())
        methods = r["methods"]
        assert methods["row"]["certified_codes"] == r["d"]*16 and methods["row"]["matrix_test"]
        assert methods["row"]["fallback_codes"] == 0 and len(methods) == 6
        for run in methods.values():
            xs = run["repeats_ms"]
            assert len(xs) == 5 and all(abs(sum(v.values())-2*v["total"]) < 1e-8 for v in xs)
            assert run["median_ms"]["total"] == median(v["total"] for v in xs)
        print("C logged width, checked and feature medians in ms", r["d"],
              *(format(methods[k]["median_ms"]["total"], ".3f") for k in ("row", "feature")))


one_row()
costs()


def scalar_books():
    # Direct GL(2) search, independent of the one-entry repair and basis lemma.
    books = [(0,), (2,), (-1, 1), (-2, 1), (0, 1), (1, 2), (-1, 0, 1)]
    rules = [(b, m) for b in books for m in range(1 << (len(b)-1))]
    matrices = set()
    for a, b, c, d in product(range(-2, 3), repeat=4):
        det = a*d-b*c
        if det:
            for s in (1, 2):
                g = (F(a, s), F(b, s), F(c, s), F(d, s))
                h = (F(d*s, det), F(-b*s, det), F(-c*s, det), F(a*s, det))
                matrices.update(((g, h), (h, g)))
    zero, e, other = (0, 0), (1, 0), (0, 1)
    pairs = [(zero, zero), (zero, e), (e, zero), (e, other), (e, e), (e, (-1, 0))]
    @cache
    def rounded(rule, x):
        book, m = rule
        dist = min(abs(x-a) for a in book)
        choices = [a for a in book if abs(x-a) == dist]
        return choices[-1] if m & (1 << book.index(choices[0])) else choices[0]

    gaps = tested = 0
    for left, right in pairs:
        target = dot(left, right)
        images = set()
        for (a, b, c, d), (p, q, r, s) in matrices:
            assert (a*p+b*r, a*q+b*s, c*p+d*r, c*q+d*s) == (1, 0, 0, 1)
            x = (a*left[0]+c*left[1], b*left[0]+d*left[1])
            y = (p*right[0]+q*right[1], r*right[0]+s*right[1])
            assert dot(x, y) == target
            images.add((x, y))
        def decode(rule, side):
            return [tuple(rounded(rule, x) for x in pair[side]) for pair in images]
        xs = {rule: decode(rule, 0) for rule in rules}
        ys = {rule: decode(rule, 1) for rule in rules}
        losses = {}
        for l, r in product(rules, repeat=2):
            A, B = l[0], r[0]
            U = A if any(left) else (rounded(l, 0),)
            V = B if any(right) else (rounded(r, 0),)
            def lower(u, v):
                return min((i*j+k*h-target)**2 for i, j, k, h in product(u, v, u, v))
            loss = min((a*c+b*d-target)**2 for (a,b), (c,d) in zip(xs[l], ys[r]))
            assert loss == lower(U, V) == losses.setdefault((A, B), loss), (left, right, l, r)
            gaps += loss > lower(A, B)
            tested += 1
    print("C4 GL(2) matrices, minima at lower bound, gaps from unrestricted alphabet",
          len(matrices), tested, gaps)
    # For ternary ties the two factors at product 1/4 can both reach 1/2 only at t=1/2.
    for mask, expected in ((1, F(9, 16)), (3, F(1, 16))):
        rule = ((-1, 0, 1), mask)
        def diagonal(w):
            return {rounded(rule, t)*rounded(rule, w/t)
                    for t in (F(1, 4), F(1, 2), 1, F(3, 2), 2)}
        def loss(b):
            return min((sum(x)-sum(b))**2 for x in product(*(diagonal(w) for w in b)))
        assert loss((F(1, 4),)*3) == expected
        assert loss((F(3, 4), F(0), F(0))) == F(1, 16)
    # A single map rounds two equal zeros identically, separate maps could cancel.
    assert [(2*rounded(((-1, 1), t), 0))**2 for t in (0, 1)] == [4, 4]
    assert sum(rounded(((-1, 1), t), 0) for t in (0, 1)) == 0
    assert [(rounded(((0, 1), t), F(1, 2))-F(1, 2))**2 for t in (0, 1)] == [F(1, 4)]*2
    assert rounded(((-1, 0, 1), 0), 100) == 1
    print("C4 diagonal loss at 3/4 changes from 9/16 to 1/16 with the midpoint rule")


scalar_books()


def stored_costs():
    rows = json.loads((later/"pack.json").read_text())["records"]
    runs = json.loads((later/"census.json").read_text())["projections"]
    banks, stops = {}, []
    guaranteed = 0
    assert len(rows) == len(runs) == 168
    for pos, (s, p) in enumerate(zip(rows, runs)):
        assert pos == s["pos"] == p["pos"] and s["name"] == p["name"] and s["layer"] == p["layer"]
        m, k = s["shape"]
        g = (m+63)//64
        a = 1046+(32*m-1).bit_length()+2*(k-1).bit_length()
        b = 517+2*(k-1).bit_length()
        bound = 56+(2*a+7)//8+(2*g*b+7)//8
        assert (m, k, g) == (p["m"], p["d"], p["tiled"]["blocks"])
        assert s["bound"] == bound and s["sketch"] <= bound and s["raw"] == 128*k
        totals = banks.setdefault(s["bank"], [128*k, 0, 0])
        assert totals[0] == 128*k
        totals[1] += bound
        totals[2] += s["sketch"]
        assert p["tiled"]["completed"]
        if g <= 16:
            guaranteed += 1
            assert p["tiled"]["expanded"] <= 2*(2**g-1)
            assert 3*2**g+g+65 <= 196689
        cost = p["tiled"]["expanded"]+p["row"]["expanded"]+(2**(g+1)-1 if g <= 16 else 0)
        assert cost <= 50_000_000
        if not p["row"]["completed"]:
            assert p["row"]["stop_work"] and not p["row"]["stop_space"]
            stops.append(pos)
    assert all(y < x for x, y, z in banks.values())
    assert len(banks) == 96 and guaranteed == 120
    assert stops == [123, 138, 144, 151, 158, 165, 166]
    total = tuple(map(sum, zip(*banks.values())))
    assert total == (23199744, 693432, 115420)
    print("C bank totals from records, raw bytes, upper bound, reported sketch bytes", *total)
    print("Shared tile passes by shape, complete, row stops", guaranteed, len(runs), stops)


def shared_example():
    # For these two rows the positive half grid near the scale is 1/1024 or 1/512.
    def price(row, divisor):
        ticks = 1024 if row[0] == 8 else 512
        scale = F(round(F(row[0]*ticks, divisor)), ticks)
        return tuple(((z-min(7, round(z/scale))*scale)*512)**2 for z in row)
    pairs = []
    for i in range(4):
        a = price([8, 1], 7+(i & 1))
        b = price([16, 4], 7+(i >> 1))
        pairs.append((a[0]+b[0], a[1]+b[1]))
    assert all(a+d == b+c for a, b, c, d in zip(*pairs))
    assert min(a for a,b in pairs if b <= 85264) == pairs[1][0] == 262148
    assert tuple((x+15*y)/16 for x,y in zip(pairs[2], pairs[0])) == (F(262163, 4), 85264)
    assert pairs[0][1] > 85264
    print("Shared deterministic minimum 262148, randomized expected value 262163/4")
    for t in (F(1, 2), F(1, 4), F(1, 8)):
        draws = [(0, 2, 0), (1, 4, 0), (4, 2, 1), (4, 2, 2)]
        maps = [{0: t, 1: t, 4: 4}, {2: 2, 4: 4/t}, {0: 1, 1: 1, 2: 2}]
        losses = [sum((F(v[0]*v[j])-maps[0][v[0]]*maps[j][v[j]])**2 for v in draws)/4
                  for j in (1, 2)]
        assert losses == [t*t, t*t/2]
    print("Shared four-draw local sequence verified at t = 1/2, 1/4, 1/8")


stored_costs()
shared_example()
