"""Independent finite checks for layer metrics. Use Python 3.11 with -B and assertions."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from random import Random
from runpy import run_path
import sys


def pins():
    lines = Path(__file__).with_name("inputs.sha256").read_text().splitlines()
    for line in lines:
        digest, name = line.split()
        assert sha256((root / name).read_bytes()).hexdigest() == digest, name
    return len(lines)


def point(row, strict):
    a, b, p, q = row
    assert a > 0 and b > 0
    if p >= 0 > q:
        return True
    if q >= 0 > p:
        return False
    delta = (1 if p >= 0 else -1) * (p*p*b - q*q*a)
    return delta > 0 or (delta == 0 and not strict)


def on_positive_axis(coeffs, strict):
    """Ascending coefficients. Strip powers of x and use the discriminant."""
    while coeffs and coeffs[-1] == 0:
        coeffs.pop()
    while coeffs and coeffs[0] == 0:
        coeffs.pop(0)
    if not coeffs:
        return not strict
    if min(coeffs[0], coeffs[-1]) < 0:
        return False
    if min(coeffs) >= 0:
        return True
    if len(coeffs) == 3:
        c, b, a = coeffs
        disc = b*b - 4*a*c
    else:
        d, c, b, a = coeffs
        disc = 18*a*b*c*d - 4*b**3*d + b*b*c*c - 4*a*c**3 - 27*a*a*d*d
    # Positive ends and a negative interior coefficient rule out all roots negative.
    # If all roots are real, exactly two are positive counting multiplicity.
    return disc < 0 or (disc == 0 and not strict)


def segment(u, v, strict):
    """Split at each dot zero and use the signed squared difference in weight space."""
    knots = {F(0), F(1)}
    for x, y in zip(u[2:], v[2:], strict=True):
        if x*y < 0:
            knots.add(F(x, x-y))
    rows = [[(w.denominator-w.numerator)*x+w.numerator*y for x, y in zip(u, v, strict=True)]
            for w in sorted(knots)]
    if not all(point(r, strict) for r in rows):
        return False
    for (a, b, p, q), (e, f, r, s) in zip(rows, rows[1:]):
        if (p+r >= 0) != (q+s >= 0):
            if p+r < 0:
                return False
            continue
        coeffs = [p*p*b - q*q*a, p*p*f + 2*p*r*b - q*q*e - 2*q*s*a,
                  r*r*b + 2*r*p*f - s*s*a - 2*s*q*e, r*r*f - s*s*e]
        if not on_positive_axis([x if p+r >= 0 else -x for x in coeffs], strict):
            return False
    return True


def compare(rows, strict):
    passing = [point(row, strict) for row in rows]
    expected = next(((i, i) for i, p in enumerate(passing) if not p), None)
    if expected is None:
        expected = next(((i, j) for i, j in combinations(range(len(rows)), 2)
                         if not segment(rows[i], rows[j], strict)), None)
    if all(passing) and len(rows) == 2:
        assert lm.edge(*rows, strict) == (expected is None)
    got = lm.reversal(rows, strict)
    assert got == expected, (rows, strict, got, expected)
    return got


def pair_checks():
    bank = list(product((1, 4), (1, 4), (-3, -1, 0, 1, 3), (-3, -1, 0, 1, 3)))
    count = 0
    for u, v, strict in product(bank, bank, (False, True)):
        compare([u, v], strict)
        count += 1
    rng = Random(834406)
    for _ in range(180):
        rows = [(rng.randint(1, 35), rng.randint(1, 35), *sorted(
            (rng.randint(-20, 20), rng.randint(-20, 20)), reverse=True)) for _ in range(4)]
        for strict in (False, True):
            compare(rows, strict)
    # P(t)=(t-2)^2 times 1, (4+t), or (4-t). Perturb by a very small signed constant.
    m = 1 << 180
    for (a, b, c, d), shift, strict in product(
            [(4, -4, 1, 0), (16, -12, 0, 1), (16, -20, 8, -1)], (-1, 0, 1), (False, True)):
        rows = [(x, 1, m*(a+c*x)+shift, -m*(b+d*x)) for x in (1, 9)]
        assert (compare(rows, strict) is None) == (shift > 0 or (shift == 0 and not strict))
        compare(rows[::-1], strict)
        compare([(b, a, -q, -p) for a, b, p, q in rows], strict)
    # t^3-15t on [1,3] and its reflection have minimum -10 sqrt(5).
    for eps in (0, 1):
        k = isqrt(500*m*m) + eps
        for a, b, c, d in [(k, -15*m, 0, m), (k+4*m, -33*m, 12*m, -m)]:
            rows = [(x, 1, a+c*x, -b-d*x) for x in (1, 9)]
            assert (compare(rows, False) is None) == bool(eps)
    print(count, "ordered two-vertex checks and 360 four-vertex checks passed")
    print("Quadratic and cubic tangencies, both cubic signs, 180-bit perturbations passed")


def cosine(rows, num=4, den=5):
    """Minimize the squared difference over the original unit interval."""
    if min(min(a, b) for a, b, c in rows) <= 0:
        return False, False, None

    def f(r):
        a, b, c = r
        return (den*c)**2 - num*num*a*b

    for i, r in enumerate(rows):
        if r[2] < 0 or f(r) < 0:
            return True, False, [i, i]
    for i, j in combinations(range(len(rows)), 2):
        u, v = rows[i], rows[j]
        a = f([x-y for x, y in zip(u, v, strict=True)])
        b = f(v) - f(u) - a
        if -2*a < b < 0 and 4*a*f(u) < b*b:
            return True, False, [i, j]
    return True, True, None


def verdict(d):
    return d["defined"], d["passes"], d["witness"]


def cosine_checks():
    bank = [(a, b, c) for a, b in product((1, 4, 9), repeat=2)
            for c in {-1, 0, 1, isqrt(a*b)-1, isqrt(a*b)}]
    bank += [(0, 1, 0), (1, 0, 0), (5, 5, 4)]
    count = 0
    for u, v, (n, d) in product(bank, bank, [(1, 3), (4, 5), (1, 1)]):
        got = lm.alignment([u, v], n, d)
        assert verdict(got) == cosine([u, v], n, d)
        count += 1
    graphs = 0
    for masks in product(range(16), repeat=3):
        brute = max([0] + [k for k in (1, 2, 3) for ins in combinations(range(3), k)
                           for outs in combinations(range(4), k)
                           if all(masks[i] & (1 << j) for i in ins for j in outs)])
        assert lm.obstruction(masks) == brute
        graphs += 1
    print(count, "alignment checks and", graphs, "3 by 4 crossing graphs passed")


def priorities(projections):
    return sorted(range(64), key=lambda i: (-projections[i], i))


def compare_order(ids, ref, labels):
    ranks = [ref.index(i) for i in ids]
    inv = sum(sum(y < x for y in ranks[k+1:]) for k, x in enumerate(ranks))
    hit = sum(x < 16 for x in ranks[:16])
    return dict(inversions=inv, tau=1-inv/1008, overlap=hit, recall=hit/16,
                exact_set=hit == 16, exact_order=inv == 0,
                scores_at_equal_rank=sum(i == x for i, x in enumerate(ranks)),
                matching=sum(labels[i+1] == labels[0] for i in ids[:16]))


def vertices(rows, mild):
    if not mild:
        return rows
    h = len(rows)
    return [tuple(sum((1+h*(i == j))*x for j, x in enumerate(col)) for col in zip(*rows))
            for i in range(h)]


def receipt():
    """Construct two-dimensional groups. All candidate norms match within each group."""
    rng = Random(13801)
    bank = [(5, 0), (4, 3), (3, 4), (0, 5), (-3, 4), (-4, 3), (-5, 0)]
    coords = [[rng.choice(bank) for _ in range(64)] for _ in range(26)]

    def split(x):
        # Input gradient is minus half of its output counterpart.
        y = x[0]
        return [y, y/4, -y/2, -y/2, *x[1:]]

    dots = [split([g[i][0] for g in coords]) for i in range(64)]
    norms, query = [split([25]*26)]*64, split([1]*26)
    stamp = dict(profile_source=sha256((root/"t/night_layers.py").read_bytes()).hexdigest(),
                 observer_s=1/16)
    samples = [dict(**stamp, scored=list(range(i, i+4)), components=[norms[i:i+4], dots[i:i+4]])
               for i in range(0, 64, 4)]
    h = priorities([r[0] for r in dots])
    f = priorities([sum(r) for r in dots])
    head = dict(query=dict(norm2=1), rows=[[25, v[0]] for v in dots], order=h)
    full = dict(query=dict(**stamp, components=query, norm2=sum(query)), samples=samples,
                rows=[[sum(n), sum(v)] for n, v in zip(norms, dots)], order=f)
    labels = [j % 4 for j in range(65)]
    sets = [range(64), h[:16], f[:16], range(3, 64, 4)]
    means, grams = [], []
    for g, group in enumerate(coords):
        means.append([tuple(sum(group[i][a] for i in ids)/len(ids)/(2 if g == 0 else 1)
                            for a in (0, 1)) for ids in sets])
        grams.append([[x*u+y*v for x, y in means[-1]] for u, v in means[-1]])
    raw = dict(idx=0, subject="synthetic", labels=labels, head=head, full=full,
               direction=dict(parts=[[[x for x in r[:3]] for r in g[:3]] for g in grams]))
    out = report.profile(raw)
    assert out["same_head"] and out["same_full"] and out["observer_s"] == 17/16
    assert out["reduction_error"] == out["scalar_cauchy_violations"] == 0
    names = ["embedding", "small"] + [f"block_{i:02d}" for i in range(24)]
    groups = [[r[0]/4] + list(r[4:]) for r in dots]
    solo = {s: priorities([x[j] for x in groups]) for j, s in enumerate(names)}
    omit = {s: priorities([sum(x)-x[j] for x in groups]) for j, s in enumerate(names)}
    through = dict(readout=h, tied=f, plus_small=priorities([x[0]+sum(x[4:]) for x in dots]))
    for k in range(24):
        through[f"through_{k:02d}"] = priorities([x[0]+sum(x[5+k:]) for x in dots])
    for key, ranks in [("through", through), ("solo", solo), ("omit", omit)]:
        for suffix, ref in [("", f), ("_head", h)]:
            assert out[key+suffix] == {s: compare_order(ids, ref, labels) for s, ids in ranks.items()}
    for name in ["all", "mild"]:
        # Candidate norms match, so only the orders at the vertices are needed here.
        orders = [priorities(xs) for xs in vertices(list(zip(*groups)), name == "mild")]
        positions = [[o.index(i) for i in h] for o in orders]
        edges = {(i, j) for i, j in combinations(range(64), 2) if any(r[i] > r[j] for r in positions)}
        masks = [sum(1 << (j-16) for j in range(16, 64) if (i, j) in edges) for i in range(16)]
        r = out[name]
        assert r["possible"] == len(edges) and r["interior_only"] == 0
        assert r["cross"] == sum(m.bit_count() for m in masks)
        assert [int(x, 16) for x in r["edges_hex"]] == masks
    for i, j in [(1, 2), (3, 2)]:
        answers = report.directions(grams, i, j)
        if i == 1:
            assert answers == out["updates"]
        for key in ("centered", "raw"):
            rows = []
            for group in means:
                p, q = group[0] if key == "centered" else (0, 0)
                x, y = group[i][0]-p, group[i][1]-q
                u, v = group[j][0]-p, group[j][1]-q
                rows.append((x*x+y*y, u*u+v*v, x*u+y*v))
            for k, rows2 in [("ordinary", [tuple(map(sum, zip(*rows)))]),
                             ("all", rows), ("mild", vertices(rows, True))]:
                assert verdict(answers[key][k]) == cosine([tuple(map(F, row)) for row in rows2])
    print("158 rank profiles, both reversal graphs and 12 fixed-set update verdicts matched")
    for source, key, replacement in [(full["query"], "profile_source", "wrong"),
                                     (samples[0], "scored", [3, 2, 1, 0]),
                                     (head["query"], "norm2", 2), (full["query"], "norm2", 1)]:
        old = source[key]
        source[key] = replacement
        try:
            report.moments(raw)
        except AssertionError:
            pass
        else:
            raise AssertionError("accepted inconsistent synthetic receipt")
        source[key] = old


def boundaries():
    floats = [[0.0, -1.25, 2**-1074, float.fromhex("0x1.fffffffffffffp+1023")]]
    exact, scale = lm.integers(floats)
    assert [F(x, scale) for x in exact[0]] == list(map(F, floats[0]))
    ids = list(range(64))
    for left, right in [(16, 15), (15, 16)]:
        norms = [[1]*26 for _ in ids]
        dots = [[20 if i < 15 else 0]*26 for i in ids]
        norms[left], dots[left], dots[right] = [1, 9]*13, [5, 13]*13, [4]*26
        head = [*ids[:15], left, right, *ids[17:]]
        grouped = [[400]*26, *norms, *dots]
        for mild in [False, True]:
            r = report.robust(grouped, head, mild)
            assert r["interior_only"] == r["possible"] == r["max_displaced"] == (left > right)
            assert r["exact_set"] == r["exact_order"] == (left < right)
    for i in (0, 1):
        missing = [r[:] for r in grouped]
        missing[i][0] = 0
        for row in missing[65:]:
            row[0] = 0
        r = report.robust(missing, head, False)
        assert not r["defined"] and not r["top"] and not r["order"]
        assert report.robust(missing, head, True)["defined"]

    gram = [[5, 5, 4], [5, 5, 4], [4, 4, 5]]
    updates = report.directions([gram]*26)
    assert not updates["centered"]["all"]["defined"] and updates["raw"]["all"]["passes"]
    gram[2][1] = 4 - 2**-50
    assert not report.update([gram]*26, 1, 2, False)["ordinary"]["passes"]
    gram[2][1] = gram[1][2] = 6
    assert report.update([gram]*26, 1, 2, False)["all"]["cauchy_violations"] == 26

    for displaced, inv in product((4, 5), (504, 505)):
        order = ids[16:16+displaced]+ids[:16]
        tail = ids[16+displaced:]
        rem = inv-16*displaced
        while tail:
            k = min(rem, len(tail)-1)
            order.append(tail.pop(k))
            rem -= k
        assert rem == 0
        dots = [[64-order.index(i)]*26 for i in ids]
        r = report.robust([[4096]*26, *[[1]*26]*64, *dots], ids, False)
        assert r["possible"] == inv and r["max_displaced"] == displaced
        assert r["order"] == (inv <= 504) and r["top"] == (displaced <= 4)
    print("Extreme dyadics, metadata, tie priority, undefined norms and threshold checks passed")

    def scores(x):
        return ([500]*16 + [700*x]*4 + [-700*x]*4 +
                [-800+i*x for i in range(20)] + [-900-i*x for i in range(20)])

    dots = [list(pair)*13 for pair in zip(scores(-1), scores(1))]
    r = report.robust([[1000000]*26, *[[1]*26]*64, *dots], ids, False)
    assert (r["possible"], r["max_displaced"], r["top"], r["order"]) == (524, 8, False, False)
    # The only crossings are at -5/7, 0, 5/7. Include each event and every open cell.
    metrics = [compare_order(priorities(scores(x)), ids, [0]*65)
               for x in [-1, F(-5, 7), F(-1, 2), 0, F(1, 2), F(5, 7), 1]]
    assert max(m["inversions"] for m in metrics) == 270
    assert min(m["overlap"] for m in metrics) == 12
    print("Conservative bounds give 524 possible inversions and 8 possible losses")
    print("Joint maxima across these mixtures are 270 inversions and 4 losses")

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    root = Path(sys.argv[1]).resolve()
    print(pins(), "input hashes matched")
    theory = root / "t" / "theory"
    sys.path[:0] = [str(root / "t"), str(theory)]
    import layer_report as report
    from theory import layer_math as lm

    buf = StringIO()
    with redirect_stdout(buf):
        run_path(str(theory / "test_layer_math.py"), run_name="__main__")
    assert buf.getvalue() == (theory / "test_layer_math.txt").read_text()
    print("Original layer tests reproduced their transcript")
    pair_checks()
    cosine_checks()
    receipt()
    boundaries()
    pins()
