"""Independent check of the four-query numerical objection. Run from repository root."""
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import comb, fsum, isfinite, nextafter, sqrt, ulp
from pathlib import Path

if not __debug__:
    raise RuntimeError("This check requires assertions")

ROOT = Path("artifacts/tc-overnight")
HERE = Path(__file__).resolve().parent
MODES = ("head", "full")
IDS = range(64)
RAYS = range(4)
FAMILIES = {"center": F(0), "moderate": F(1, 4), "unrestricted": F(1)}
SIZES = range(32, 61, 4)
RADII = [F(0)] + [F(1, x) for x in (4096, 1024, 256, 64, 16, 4, 1)]
PINS = {}

for line in (HERE / "inputs.sha256").read_text().splitlines():
    digest, name = line.split("  ")
    assert Path(name) not in PINS and sha256(Path(name).read_bytes()).hexdigest() == digest
    PINS[Path(name)] = digest


def read(name):
    path = ROOT / name
    assert path in PINS
    return json.loads(path.read_bytes())


def sym(q):
    return [[(F(x) + F(q[j][i])) / 2 for j, x in enumerate(row)] for i, row in enumerate(q)]


def psd(a):
    """Exact symmetric elimination. A zero pivot requires a zero row."""
    scale = max(v.denominator for r in a for v in r)
    assert scale & (scale - 1) == 0 and all(scale % v.denominator == 0 for r in a for v in r)
    z = [[v.numerator * (scale // v.denominator) for v in r] for r in a]
    assert z == list(map(list, zip(*z)))
    while z:
        p, *b = z[0]
        if p < 0 or (p == 0 and any(b)):
            return False
        z = [r[1:] for r in z[1:]]
        if p > 0:
            z = [[p * v - b[i] * b[j] for j, v in enumerate(row)] for i, row in enumerate(z)]
    return True


def augmented(q, d, v):
    return psd([[v, *d]] + [[d[j], *row] for j, row in enumerate(q)])


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def norm(q, w):
    return dot(w, [dot(row, w) for row in q])


def simplex_min(q, item):
    # With PSD verified, this witness and the four gradient inequalities suffice.
    v = F(item["query_min"])
    w = [F(0)] * 4
    for i, x in zip(item["support"], item["weights"], strict=True):
        w[i] = F(x)
    assert v > 0 and min(w) >= 0 and sum(w) == 1 and norm(q, w) == v
    assert all(dot(row, w) >= v for row in q)
    return v


def witness(q, d, v, k):
    # Candidate 2, q2, q0. All IDs and coordinates are zero based.
    a, b, c = (x * 2**40 for x in (v, d[0], q[0][0]))
    assert all(x.denominator == 1 for x in (a, b, c))
    assert a > 0 and d[2] == q[2][2] == v and q[2][0] * 2**40 == b - 1
    det = a * (a*c - (b-1)**2) - a * (a*c - b*(b-1)) + b * (a*(b-1) - a*b)
    assert det == -a
    eps = F(1, 2**55)
    w = [eps / 4] * 4
    w[2] += 1 - eps
    excess = dot(w, d)**2 / (v * norm(q, w)) - 1
    assert excess > 0 and k[2]**2 > q[2][2]
    print(f"Scaled witness A={a} B={b} C={c} determinant={det}")
    print(f"Raw squared ratio excess on ray 2 at 1-2^-55 = {float(excess):.12g}")


def ranks(values):
    return sorted(IDS, key=lambda i: (-values[i], i))


def lines(keys):
    # Exact dyadic coefficients, cleared to one integer scale per mode.
    den = max(x.denominator for row in keys for x in row)
    cols = [[int(x * den) for x in row] for row in keys]
    return [[(sum(row), 4 * row[j] - sum(row)) for row in cols] for j in RAYS]


def evaluate(ray, t):
    return [a * t.denominator + b * t.numerator for a, b in ray]


def panel_mode(i, m, p, r, item, failed, relative):
    orig = r["query_grams"][m]["four"]
    q = sym(orig)
    assert psd(q)
    minimum = simplex_min(q, item)
    inflated = [[x + (x / 2**40 if j == h else 0) for h, x in enumerate(row)]
                for j, row in enumerate(q)]
    # A separate diagnostic keeps the original arithmetic mean and all keys.
    s = (1, 1, -1, -1)
    delta = F(2 * ulp(max(orig[j][j] for j in RAYS)))
    new = [[F(x) + delta * s[j] * s[h] for h, x in enumerate(row)]
           for j, row in enumerate(orig)]
    assert all(F(float(x)) == x for row in new for x in row)
    qp = sym(new)
    assert psd(qp) and sum(map(sum, q)) == sum(map(sum, qp))
    q4 = fsum(x for row in orig for x in row) / 16
    assert q4 > 0 and q4 == fsum(float(x) for row in new for x in row) / 16
    inflated_center = float(sum(map(sum, inflated)) / 16)
    inflated_scores = []
    q1 = r["query_grams"][m]["one"][0][0]
    assert q1 > 0
    relative.append(delta / minimum)
    keys, scores, singles = [], [], []
    for n in IDS:
        raw = r["dots"][m][n]
        v = F(p[m]["rows"][n][0])
        assert v > 0 and len(raw) == 5 and all(map(isfinite, raw))
        d = list(map(F, raw[1:]))
        k = [F(x / sqrt(v)) for x in raw[1:]]
        keys.append(k)
        scores.append((fsum(raw[1:]) / 4) / sqrt(float(v) * q4))
        inflated_scores.append((fsum(raw[1:]) / 4) / sqrt(float(v) * inflated_center))
        singles.append(raw[0] / sqrt(float(v) * q1))
        for label, a, b in (("raw", d, v), ("normalized", k, F(1))):
            if not augmented(q, a, b):
                failed.setdefault((i, m, label), []).append(n)
                if label == "normalized":
                    assert any(a[j]**2 > q[j][j] for j in RAYS)
            assert augmented(inflated, a, b) and augmented(qp, a, b)
        if i == 14 and n == 2:
            if m == "full":
                witness(q, d, v, k)
            print(f"Panel 14 {m} normalized endpoint 2 squared excess = {float(k[2]**2/q[2][2]-1):.12g}")
            print(f"Panel 14 {m} minimum = {float(minimum):.12g}, delta = {delta}, "
                  f"relative bound = {float(delta/minimum):.12g}")
    for tag, vals in (("four", scores), ("one", singles)):
        assert vals == r["choices"]["scores"][m][tag]
        assert ranks(vals) == r["choices"]["order"][tag + "_" + m]
    assert ranks(singles) == p[m]["order"] and ranks(scores) == ranks(list(map(sum, keys)))
    assert ranks(inflated_scores) == ranks(scores)
    return keys


def discordance(a, b):
    pos = {x: j for j, x in enumerate(b)}
    return sum(pos[i] > pos[j] for i, j in combinations(a, 2))


def controls(p, r, four, cell):
    # The update Gram is separate from the query Gram and the per-row dots.
    h = r["gram"]
    gram = sym(h)
    assert psd(gram)
    orders = r["choices"]["order"]
    for tag, count in (("one", 1), ("four", 4)):
        labels = r["query_labels"][:count]
        assert ranks([labels.count(t) for t in p["labels"][1:]]) == orders[tag + "_label"]
        ref = tag + "_full"
        for kind in ("head", "label"):
            key = tag + "_" + kind
            a, b = orders[key], orders[ref]
            hits = len(set(a[:16]) & set(b[:16]))
            n = discordance(a, b)
            rec = four["results"][key]
            assert rec["rank"]["overlap"] == hits and rec["rank"]["inversions"] == n
            x, y = map(r["order"].index, (key, ref))
            for centered, name in ((True, "centered"), (False, "raw")):
                def value(g, u, v, add):
                    if not centered:
                        return g[u][v]
                    return add((g[u][v], -g[u][0], -g[0][v], g[0][0]))

                pairs = [(x, x), (y, y), (x, y)]
                s, t, c = [value(h, u, v, fsum) for u, v in pairs]
                assert s > 0 and t > 0 and c / sqrt(s*t) == rec[name] == r["metrics"][key][name]
                u, v, z = [value(gram, u, v, sum) for u, v in pairs]
                assert u > 0 and v > 0 and z*z <= u*v
                exact_pass = z >= 0 and 25*z*z >= 16*u*v
                assert exact_pass == (rec[name] >= 0.80)
                if centered:
                    direction = exact_pass
            assert rec["passed"] == dict(top=hits >= 12, order=n <= 504, direction=direction,
                                          joint=hits >= 12 and direction)
            if key == "four_head":
                assert cell["hits"] == hits and cell["centered"] == rec["centered"]
                assert cell["targets"] == dict(direction=direction, recall=hits >= 12)


def as_cap(item):
    return F(item["radius"]), item["inclusive"]


def capacity(rays, winners):
    # At the first loss one winner and one outsider tie on a vertex.
    # A smaller-ID winner owns the tie.
    limit = (F(1), True)
    others = set(IDS) - winners
    for row in rays:
        for i in winners:
            for j in others:
                a, b = row[i][0] - row[j][0], row[i][1] - row[j][1]
                assert a > 0 or (a == 0 and i < j)
                if a + b < 0 or (a + b == 0 and i > j):
                    limit = min(limit, (F(-a, b), i < j))
    return limit


def cells(r, cell, bank):
    assert cell["eligible"]
    for m in MODES:
        item = cell["by_mode"][m]
        winners = set(ranks(evaluate(bank[m][0], F(0)))[:16])
        assert sorted(winners) == item["indices"] == r["choices"]["sets"]["four_" + m]
        assert item["center_match"]
        cap = capacity(bank[m], winners)
        assert cap == as_cap(item["cap"])
        for t in RADII + [cap[0]]:
            choices = [set(ranks(evaluate(ray, t))[:16]) == winners for ray in bank[m]]
            assert all(choices) == ((t, True) <= cap)
    a, b = [as_cap(cell["by_mode"][m]["cap"]) for m in MODES]
    assert as_cap(cell["common"]) == min(a, b) and as_cap(cell["full"]) == b


def cutoffs(rays, record):
    for name, limit in FAMILIES.items():
        tags = []
        for j, ray in enumerate(rays):
            values = list(zip(evaluate(ray, F(0)), evaluate(ray, limit), strict=True))
            tags.append(values)
            assert status(values) == record["by_ray"][name][j]
            if limit == 1:
                roots = {F(-a, b) for a, b in ray if (a > 0) != (a + b > 0)}
                got = record["paths"][j]
                assert got["switches"] == status(values)["fallback"]
                assert len(roots | {F(0), F(1)}) == got["boundaries_including_endpoints"]
        all_ends = [[v for path in tags for v in path[i]] for i in IDS]
        assert status(all_ends) == record["union"][name]


def status(values):
    a = sum(min(v) > 0 for v in values)
    b = sum(max(v) <= 0 for v in values)
    return dict(positive=a, nonpositive=b, fallback=64-a-b)


def interval(item):
    return F(item["endpoint"]), item["inclusive"]


def threshold(m):
    if m == 64:
        return 504
    n = comb(m, 2)
    return max(48 * n // 496, 504 - 2016 + n, 183 * n // 1540 if m >= 56 else 0)


def panel14(bank, draw, path, radius, cell, full_keys):
    # Direct sorts at all ties and inside each open interval. No incremental sweep.
    sizes = [*SIZES, 64]
    assert sorted(draw) == list(IDS)
    worst = {m: {name: 0 for name in FAMILIES} for m in sizes}
    caps = {m: (F(1), True) for m in sizes}
    for j in RAYS:
        knots = set(FAMILIES.values())
        for m in MODES:
            for (a, b), (c, d) in combinations(set(bank[m][j]), 2):
                if b != d:
                    t = F(a-c, d-b)
                    if 0 <= t <= 1:
                        knots.add(t)
        verts = sorted(knots)
        tests = [(t, (t, False)) for t in verts]
        tests += [((x+y)/2, (x, True)) for x, y in zip(verts, verts[1:])]
        for t, failed_cap in tests:
            orders = [ranks(evaluate(bank[m][j], t)) for m in MODES]
            for size in sizes:
                picked = set(draw[:size])
                n = discordance(*([i for i in row if i in picked] for row in orders))
                if n > threshold(size):
                    caps[size] = min(caps[size], failed_cap)
                for name, stop in FAMILIES.items():
                    if t <= stop:
                        worst[size][name] = max(worst[size][name], n)
    for size in sizes:
        rec = radius["truth"] if size == 64 else radius["tests"][str(size)]
        assert rec["cap"] == threshold(size) and caps[size] == interval(rec["interval"])
        assert not rec["invalid"]
    best = max(caps[m] for m in SIZES)
    assert best == interval(radius["best"]) and radius["overclaim"] == (best > caps[64])
    for name, stop in FAMILIES.items():
        rec = path["ranking"][name]
        assert (worst[32][name], worst[64][name]) == (rec["pilot"]["inversions"], rec["maximum"])
        assert rec["approved"] == (worst[32][name] <= threshold(32))
        assert rec["good"] == (worst[64][name] <= 504)
        first = next((m for m in SIZES if (stop, True) <= caps[m]), None)
        pol = radius["policies"][name]
        assert first == pol["first_stage"] and pol["approved"] == (first is not None)
        assert pol["good"] == rec["good"] and pol["pass32"] == rec["approved"]
    print(f"Panel 14 pilot and full maxima in center, moderate, unrestricted order = "
          f"{list(worst[32].values())} and {list(worst[64].values())}")
    print(f"Panel 14 best pilot endpoint = {best[0]} closed={best[1]}, "
          f"truth = {caps[64][0]} closed={caps[64][1]}")
    # Boundary illustration only. Lower coordinate 2 of all copies of candidate 2.
    t, closed = as_cap(cell["common"])
    assert not closed
    winners = set(cell["by_mode"]["full"]["indices"])
    original = evaluate(bank["full"][2], t)
    assert original[2] == original[4] and set(ranks(original)[:16]) != winners
    alt = [row.copy() for row in full_keys]
    changed = 0
    for row in alt:
        if row == full_keys[2]:
            row[2] = F(nextafter(float(row[2]), 0.0))
            changed += 1
    assert changed == 19
    assert all(set(ranks(evaluate(row, t))[:16]) == winners for row in lines(alt))
    print(f"Panel 14 open common endpoint = {t}, ID 2 ties ID 4 on ray 2")
    print("A one-step decrease in coordinate 2 for 19 copies preserves the full center set at all four vertices there")


def main():
    print(f"Verified {len(PINS)} input digests")
    four, paths, radius, cell = [read(f"reports/{name}.json") for name in ("four", "paths", "radius", "cells")]
    draws = read("plans/query-draws.json")
    assert radius["permutation"] == paths["secondary_draws"] == PINS[ROOT / "plans/query-draws.json"]
    assert all(len(rows) == 26 for rows in (four["rows"], paths["rows"], radius["tasks"], cell["rows"]))
    failed, relative = {}, []
    for i in range(26):
        source, panel = f"t/four/four-{i:02d}.json", f"t/panels/final-{i:02d}.json"
        r, p = read(source), read(panel)
        f, q, z, c = four["rows"][i], paths["rows"][i], radius["tasks"][i], cell["rows"][i]
        assert r["idx"] == p["idx"] == f["idx"] == q["idx"] == c["i"] == z["i"] == i
        assert r["subject"] == p["subject"] == f["name"] == q["task"] == z["task"] == c["task"]
        assert PINS[ROOT / source] == f["digest"] == q["source"] == z["record"] == c["source"]
        assert PINS[ROOT / panel] == r["canonical"] == f["canonical"] == q["panel"]
        assert z["valid"] and all(v["pilot"]["valid"] for v in q["ranking"].values())
        assert all(q["center_matches"][m] for m in MODES)
        keys = {m: panel_mode(i, m, p, r, c["by_mode"][m], failed, relative) for m in MODES}
        bank = {m: lines(keys[m]) for m in MODES}
        controls(p, r, f, c)
        cells(r, c, bank)
        cutoffs(bank["full"], q["cutoff"])
        if i == 14:
            assert r["subject"] == "moral_scenarios"
            assert c["centered"] == 1 and c["hits"] == 16
            panel14(bank, draws["indices"][r["subject"]], q, z, c, keys["full"])
    assert {k: len(v) for k, v in failed.items()} == {
        (14, "full", "raw"): 35, (14, "full", "normalized"): 34, (14, "head", "normalized"): 34}
    for (i, m, label), ids in sorted(failed.items()):
        print(f"Panel {i} {m} {label} non-PSD {len(ids)}/64, IDs {ids}")
    assert failed[14, "head", "normalized"] == failed[14, "full", "normalized"]
    assert len(relative) == 52 and max(relative) < F(9, 10**13)
    print("26 panels, 52 PSD query Grams, 52 positive simplex minima, 26 PSD aggregate update Grams")
    print("Before perturbation, 35/3328 raw and 68/3328 normalized augmentations fail PSD")
    print("Both query-only perturbations give 0/3328 raw and 0/3328 normalized PSD failures")
    print("Center orders unchanged under both perturbations, center sums unchanged for the rank-one diagnostic")
    print(f"Rank-one diagnostic, worst relative simplex bound across 52 = {float(max(relative)):.12g}")
    print("All center orders, control decisions, cell caps, transfers and cutoff trit counts agree")
    print("All 8 pilot sizes and full validation replayed directly at every ranking cell on panel 14")


if __name__ == "__main__":
    main()
