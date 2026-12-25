"""Independent simplex replay. Run from the repository root with assertions enabled."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import comb, isfinite, lcm, sqrt
from pathlib import Path

ROOT = Path("artifacts/tc-overnight")
MODES = ("head", "full")
SIZES = tuple(range(32, 65, 4))
RADII = {"center": (F(0), "center"), "quarter": (F(1, 4), "moderate"),
         "all": (F(1), "unrestricted")}
CAP, DEPTH, SCALE = 2047, 36, 2**40
COORDS = range(4)
CUTOFF = comb(64, 2) // 4


def data(path):
    return json.loads((ROOT / path).read_bytes())


def digest(path):
    return sha256((ROOT / path).read_bytes()).hexdigest()


def limit(m):
    pairs = comb(m, 2)
    slopes = [F(48, comb(32, 2))]
    if m >= 56:
        slopes.append(F(183, comb(56, 2)))
    return max(int(pairs * max(slopes)), CUTOFF - (comb(64, 2) - pairs))


def determinant(g):
    if len(g) == 1:
        return g[0][0]
    return sum((-1)**j * a * determinant([row[:j] + row[j + 1:] for row in g[1:]])
               for j, a in enumerate(g[0]))


def norm_floor(raw):
    """All principal minors prove PSD. Cramer's rule finds a feasible tangent bound."""
    assert len(raw) == 4 and all(len(row) == 4 for row in raw)
    g = [[(F(raw[i][j]) + F(raw[j][i])) / 2 for j in COORDS] for i in COORDS]
    floors = set()
    singular = False
    for size in range(1, 5):
        for support in combinations(COORDS, size):
            part = [[g[i][j] for j in support] for i in support]
            det = determinant(part)
            assert det >= 0
            if det == 0:
                singular = True
                continue
            q = [determinant([row[:j] + [1] + row[j + 1:] for row in part])
                 for j in range(size)]
            if min(q) <= 0:
                continue
            products = [sum(row[j] * z for j, z in zip(support, q)) for row in g]
            assert all(products[i] == det for i in support)
            if min(products) == det:
                floors.add(det / sum(q))
    assert len(floors) == 1 and min(floors) > 0
    return str(floors.pop()), singular


def tables(panel, request, ids):
    # Only the sampled rows enter coefficient conversion. Ascending original IDs
    # own all ties. The common multiplier can change when the prefix grows.
    out = []
    for mode in MODES:
        rows = []
        for i in sorted(ids):
            n = panel[mode]["rows"][i][0]
            dots = request["dots"][mode][i]
            assert isfinite(n) and n > 0 and len(dots) == 5
            rows.append(tuple(F(x / sqrt(n)) for x in dots[1:]))
        common = lcm(*(x.denominator for row in rows for x in row))
        out.append([tuple(int(x * common) for x in row) for row in rows])
    return out


def direct(bank, w):
    def order(table):
        return sorted(range(len(table)),
                      key=lambda i: (-sum(x * t for x, t in zip(table[i], w)), i))
    first, second = map(order, bank)
    rank = {i: j for j, i in enumerate(second)}
    return sum(rank[a] > rank[b] for a, b in combinations(first, 2))


def boundaries(r):
    return tuple(tuple(int(SCALE * ((1 - r) / 4 + r * (i == j))) for i in COORDS)
                 for j in COORDS)


def replay(bank, r, cap=CAP):
    """Rebuild a tree recursively using raw pair signs, without sorting scores."""
    n = len(bank[0])
    pairs = list(combinations(range(n), 2))
    ceiling = limit(n) if n >= 32 else 0
    history, samples, bounds, cache = [], [], [], {}

    def orientations(table, point):
        a, b, c, d = point
        scores = [a*x + b*y + c*z + d*t for x, y, z, t in table]
        # One byte per pair, set when the smaller ID loses strictly.
        return int.from_bytes(bytes(scores[i] < scores[j] for i, j in pairs), "little")

    def visit(tetra, depth):
        if len(history) >= cap:
            return {"status": "unknown", "reason": "cells"}
        union, intersection = 0, -1
        for point in tetra:
            if point not in cache:
                assert sum(point) == SCALE and min(point) >= SCALE * (1 - r) / 4
                h, f = [orientations(table, point) for table in bank]
                cache[point] = (h | f, h & f)
                samples.append((h ^ f).bit_count())
                if samples[-1] > ceiling:
                    assert direct(bank, point) == samples[-1]
                    history.append("x")
                    return {"status": "violation", "weight": list(point)}
            one, both = cache[point]
            union |= one
            intersection &= both
        # Every pair with a common orientation across all eight orders is safe.
        uncertain = (union ^ intersection).bit_count()
        if uncertain <= ceiling:
            history.append(".")
            bounds.append(uncertain)
            return None
        if depth >= DEPTH:
            history.append("?")
            return {"status": "unknown", "reason": "depth"}
        history.append("+")
        _, i, j = min((-sum((x - y)**2 for x, y in zip(tetra[i], tetra[j])), i, j)
                      for i, j in combinations(COORDS, 2))
        mid = tuple((x + y) // 2 for x, y in zip(tetra[i], tetra[j]))
        assert all(2 * z == x + y for x, y, z in zip(tetra[i], tetra[j], mid))
        for slot in (i, j):
            child = list(tetra)
            child[slot] = mid
            end = visit(child, depth + 1)
            if end is not None:
                return end
        return None

    result = visit(boundaries(r), 0)
    if result is None:
        assert len(bounds) == history.count("+") + 1
        assert max(samples) <= max(bounds) <= ceiling
        result = {"status": "pass", "upper": max(bounds)}
    result.update(m=n, limit=ceiling, order_pairs=len(samples), observed=max(samples),
                  tree="".join(history), visits=len(history))
    return result


def bill(cases, policy):
    audits = [case[-1]["status"] for case in cases]
    reached, stops, validated = [], [], Counter()
    for case, audit in zip(cases, audits):
        if policy == "audit":
            reached.append(case[-1])
            continue
        eligible = case[:1] if policy == "fixed" else case[:-1]
        first = next((i for i, t in enumerate(eligible) if t["status"] == "pass"), None)
        reached.extend(eligible if first is None else eligible[:first + 1])
        if first is not None:
            stops.append(eligible[first]["m"])
            validated[audit] += 1
    n = len(cases)
    head = sum(64 - m for m in stops)
    return dict(abstain=n-len(stops) if policy != "audit" else None,
                assured=len(stops) if policy != "audit" else None, truth=dict(Counter(audits)),
                tests=dict(Counter(t["status"] for t in reached)),
                stops=dict(Counter(map(str, stops))), queries=4*n,
                full=64*n-head, head_only=head, coefficient_row_pairs=sum(t["m"] for t in reached),
                order_pairs=sum(t["order_pairs"] for t in reached),
                visits=sum(t["visits"] for t in reached),
                wrong=validated["violation"], unknown=validated["unknown"])


def compare_rays(name, cases, old, paths):
    radius, family = RADII[name]
    lost, statuses, augmented = Counter(), Counter(), Counter()
    for case, prior, path in zip(cases, old, paths, strict=True):
        audit = case[-1]["status"]
        max_ray = path["ranking"][family]["maximum"]
        assert audit != "pass" or max_ray <= case[-1]["upper"]
        augmented["violation" if max_ray > CUTOFF else audit] += 1
        eligible = []
        for t in case[:-1]:
            stage = prior["tests"][str(t["m"])]
            assert stage["cap"] == t["limit"] and not stage["invalid"]
            bound = stage["interval"]
            good = (F(bound["endpoint"]), bound["inclusive"]) >= (radius, True)
            assert t["status"] != "pass" or good
            if good:
                eligible.append(t["status"])
                statuses[t["status"]] += 1
        assert bool(eligible) == prior["policies"][family]["approved"]
        if eligible and "pass" not in eligible:
            lost["+".join(sorted(set(eligible)))] += 1
    print(name, "ray-passing prefixes", dict(sorted(statuses.items())),
          "lost optional", dict(sorted(lost.items())), "audit with rays", dict(sorted(augmented.items())))


def examples():
    zero = (0, 0, 0, 0)
    low = (-1, -1, -1, -1)
    tied = [[(0, -1, -1, -1), zero], [low, zero]]
    assert replay(tied, F(1))["weight"] == [SCALE, 0, 0, 0]
    assert replay([row[::-1] for row in tied], F(1))["upper"] == 0
    assert replay(tied, F(1, 4))["upper"] == 0
    moving = [(-1, 1, 2, 2), zero]
    assert replay([moving, moving], F(1), cap=1)["reason"] == "cells"
    # Both cross-group differences start at 1 and end at -1 on ray 0.
    # On the other three rays both differences are strictly positive.
    bank = [[row] * 32 + [zero] * 32 for row in [(-1, 1, 2, 2), (-1, 3, 1, 1)]]
    assert direct(bank, [5, 3, 0, 0]) == replay(bank, F(1))["observed"] == 1024
    print("isolated tie, reversed IDs, common crossing and off-ray witness checked")


def run():
    if not __debug__:
        raise RuntimeError("assertions required")
    examples()
    report = data("reports/simplex.json")
    scheduled = data("plans/draws.json")
    draws = data("plans/query-draws.json")
    old = data("reports/radius.json")
    paths = data("reports/paths.json")
    assert len(scheduled["final"]) == len(report["tasks"]) == 26
    assert set(scheduled["final"]) == set(draws["indices"]) and len(draws["indices"]) == 26
    assert scheduled["training_plan_sha256"] == digest("plans/training.md")
    assert draws["plan"] == digest("plans/query-paths.md")
    assert draws["source"] == digest("t/draw_paths.py")
    order = digest("plans/query-draws.json")
    assert old["permutation"] == paths["secondary_draws"] == order
    tasks, singular = [], []
    print("limits", [limit(m) for m in SIZES])
    for i, subject in enumerate(scheduled["final"]):
        panel_file, request_file = f"t/panels/final-{i:02}.json", f"t/four/four-{i:02}.json"
        panel, request = data(panel_file), data(request_file)
        steps, ray = old["tasks"][i], paths["rows"][i]
        assert i == request["idx"] == panel["idx"] == steps["i"] == ray["idx"]
        assert subject == panel["subject"] == request["subject"] == steps["task"] == ray["task"]
        assert request["canonical"] == ray["panel"] == digest(panel_file)
        assert steps["record"] == ray["source"] == digest(request_file)
        ids = draws["indices"][subject]
        assert sorted(ids) == list(range(64))
        floors = []
        for mode in MODES:
            assert len(panel[mode]["rows"]) == len(request["dots"][mode]) == 64
            floor, flag = norm_floor(request["query_grams"][mode]["four"])
            floors.append(floor)
            if flag:
                singular.append((i, mode))
        tests = {k: [] for k in RADII}
        for m in SIZES:
            bank = tables(panel, request, ids[:m])
            for key, (radius, _) in RADII.items():
                decision = replay(bank, radius)
                assert decision == report["tasks"][i]["tests"][key][len(tests[key])], (i, key, m)
                tests[key].append(decision)
        for key, (radius, family) in RADII.items():
            record = ray["ranking"][family]
            t, j = F(record["t"]), record["ray"]
            assert 0 <= t <= radius and j in COORDS
            w = [t.denominator - t.numerator + 4*t.numerator*(j == a) for a in COORDS]
            assert direct(bank, w) == record["maximum"]
            audit = tests[key][-1]
            if record["maximum"] > CUTOFF or audit["status"] == "violation":
                witness = [str(F(x, SCALE)) for x in audit.get("weight", [])]
                print(subject, key, "ray", record["maximum"], "audit", audit["status"],
                      "observed", audit["observed"], "witness", witness)
        tasks.append(dict(subject=subject, request=digest(request_file), canonical=digest(panel_file),
                          lower=floors, tests=tests))
    print("norm floors", 2 * len(tasks), "singular", singular)
    results = {}
    for name in RADII:
        cases = [row["tests"][name] for row in tasks]
        results[name] = {}
        for policy in ("fixed", "optional", "audit"):
            b = results[name][policy] = bill(cases, policy)
            assert b == report["results"][name][policy] and b["wrong"] == b["unknown"] == 0
            print(name, policy, "stops", b["stops"], "tests", b["tests"],
                  "full/head/queries/rows/visits/orders", b["full"], b["head_only"], b["queries"],
                  b["coefficient_row_pairs"], b["visits"], b["order_pairs"])
        compare_rays(name, cases, old["tasks"], paths["rows"])
    all_tests = [t for row in tasks for series in row["tests"].values() for t in series]
    visits = sum(t["visits"] for t in all_tests)
    orders = sum(t["order_pairs"] for t in all_tests)
    print("tasks/tests/visits/orders", len(tasks), len(all_tests), visits, orders)
    print("symbols", dict(sorted(Counter("".join(t["tree"] for t in all_tests)).items())),
          "unresolved", dict(Counter(t["reason"] for t in all_tests if "reason" in t)))
    print("charged row pairs across independent radii", sum(t["m"] for t in all_tests),
          "shared row pairs", len(tasks) * sum(SIZES))
    assert report == dict(plan=digest("plans/simplex-pilot.md"), permutations=order,
                          caps=[CAP, DEPTH], denominator=SCALE, tasks=tasks, results=results,
                          visits=visits, order_pairs=orders)
    print("all simplex decisions, witnesses, charges and report fields match")


if __name__ == "__main__":
    run()
