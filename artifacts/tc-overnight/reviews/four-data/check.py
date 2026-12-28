"""Independent replay of the 26 paired final receipts, from the repository root."""
from ast import Assign, literal_eval, parse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import comb, fsum, isclose, isfinite, sqrt
from pathlib import Path
from statistics import mean, median

if not __debug__:
    raise RuntimeError("Enable assertions")

A = Path("artifacts/tc-overnight")
T = A / "t"
GROUPS = "pool one_head one_full one_label four_head four_full four_label matched".split()
CONTROLS = ["one_head", "one_label", "four_head", "four_label"]
METHODS = ("head", "full")
POSITIONS = range(64)
PINS = {"night_guard.py", "one_cpu.sh", "night_data.py", "night_direction.py",
        "night_metrics.py", "night_panel.py", "night_score.py"}
MORE = {"four_logic.py", "four_stream.py", "night_chunks.py", "night_current.py",
        "night_four.py", "night_keep.py"}
BYTES = 64 * 24 * 64 * (5 * 896 + 1152) * 4


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def source(name):
    return digest((A / "checks" if name in ("one_cpu.sh", "night_guard.py") else T) / name)


def read(path):
    return json.loads(path.read_bytes())


def close(x, y):
    assert isfinite(x) and isfinite(y) and isclose(x, y, abs_tol=2e-13, rel_tol=2e-13), (x, y)


def sym(g):
    return [[(F(x) + F(y)) / 2 for x, y in zip(row, col, strict=True)]
            for row, col in zip(g, zip(*g, strict=True), strict=True)]


def psd(g, inflate=0):
    """Exact Schur complements, including a zero pivot check."""
    a = sym(g)
    for i in range(len(a)):
        a[i][i] *= 1 + inflate
    while a:
        pivot = a[0][0]
        if pivot < 0 or (pivot == 0 and any(a[0])):
            return False
        a = [[z - x[0]*y/pivot if pivot else z for z, y in zip(x[1:], a[0][1:])]
             for x in a[1:]]
    return True


def border(g, norm, dots):
    return [[norm, *dots]] + [[d, *row] for d, row in zip(dots, g, strict=True)]


def tie_order(keys):
    return sorted(POSITIONS, key=lambda i: keys[i], reverse=True)


def ranks(p, f, stats):
    labels, queries = p["labels"][1:], f["query_labels"]
    orders = {}
    for tag, n in [("one", 1), ("four", 4)]:
        counts = Counter(queries[:n])
        orders[tag + "_label"] = tie_order([counts[l] for l in labels])
    for method in METHODS:
        norms, original, observed = zip(*p[method]["rows"], strict=True)
        dots = f["dots"][method]
        assert len(dots) == len(norms) == 64 and min(norms) > 0
        assert all(len(row) == 5 for row in dots)
        for tag, n, offset in [("one", 1, 0), ("four", 4, 1)]:
            g = f["query_grams"][method][tag]
            assert g == f["queries"][offset]["gram"][method] and len(g) == n and psd(g)
            assert all(len(row) == n and row[j] > 0 for j, row in enumerate(g))
            v = sum(F(e) for row in g for e in row)
            assert v > 0
            values, exact = [], []
            for j, (norm, row) in enumerate(zip(norms, dots, strict=True)):
                cells = row[offset:offset+n]
                if n == 1:
                    assert cells[0] == original[j] and v == p[method]["query"]["norm2"]
                else:
                    h = border(g, norm, cells)
                    if not psd(h):
                        assert psd(h, F(1, 2**40))
                        stats["augmented"].append((f["idx"], method, j))
                    assert all(F(z)**2 <= F(norm)*F(g[k][k]) for k, z in enumerate(cells))
                s = sum(map(F, cells))
                assert s*s <= v*F(norm)
                exact.append(s*abs(s)/F(norm))
                values.append(float(s)/sqrt(float(v)*norm))
            saved = f["choices"]["scores"][method][tag]
            assert values == saved
            key = tag + "_" + method
            order = orders[key] = tie_order(exact)
            assert order == tie_order(values)
            assert values[order[15]] > values[order[16]]
            if n == 1:
                assert values == list(observed) and order == p[method]["order"]
                continue
            ties = sum(comb(k, 2) for k in Counter(values).values())
            if ties:
                stats["ties"].append((p["idx"], method, len(set(values)), ties))
            # A common scaling of the query cancels in the candidate order.
            first = [r[1]/sqrt(g[0][0]*b) for r, b in zip(dots, norms)]
            assert tie_order(first) == p[method]["order"]
            stats[method].append(max(abs(x-y) for x, y in zip(first, observed)))
            # Negative control using a sum of *normalized* query vectors.
            alt = tie_order([fsum(z[j+1]/sqrt(g[j][j]) for j in range(4))/sqrt(b)
                             for z, b in zip(dots, norms)])
            stats["alt"][method] += set(order[:16]) != set(alt[:16])
    assert f["choices"]["order"] == orders and all(v == 0 for v in f["choices"]["max_abs"].values())
    sets = {k: set(order[:16]) for k, order in orders.items()}
    sets["matched"] = {j for j in POSITIONS if labels[j] == queries[0]}
    sets["pool"] = set(POSITIONS)
    assert f["choices"]["sets"] == {k: sorted(s) for k, s in sets.items()}
    return orders, sets


def rank_result(a, b):
    # Discordance is the symmetric difference of sorted-index inversion sets.
    def inv(v):
        loc = {x: i for i, x in enumerate(v)}
        return {(i, j) for i, j in combinations(POSITIONS, 2) if loc[i] > loc[j]}
    d = len(inv(a) ^ inv(b))
    hits = len(set(a[:16]) & set(b[:16]))
    return dict(overlap=hits, recall=hits/16, tau=1 - d/1008, inversions=d,
                scores_at_equal_rank=sum(x == y for x, y in zip(a, b)),
                exact_order=a == b, exact_set=hits == 16)


def gram_checks(p, f, sets):
    assert f["order"] == GROUPS and len(f["parts"]) == 26
    for g, old in zip([f["gram"], *f["parts"]],
                      [p["direction"]["gram"], *p["direction"]["parts"]], strict=True):
        assert len(g) == 8 and psd(g)
        assert [row[:3] for row in g[:3]] == old
        for i, j in combinations(range(8), 2):
            close(g[i][j], g[j][i])
            if sets[GROUPS[i]] == sets[GROUPS[j]]:
                for x, y in zip(g[i], g[j]):
                    close(x, y)
    assert f["compare_primary"] == {"max_abs": 0, "max_scaled": 0}
    for i, row in enumerate(f["gram"]):
        for j, z in enumerate(row):
            close(z, fsum(g[i][j] for g in f["parts"]))
    # Append the full query sum to the eight update means, averaging the
    # candidate dots over each recomputed membership.
    for key, sl in (("one", slice(0, 1)), ("four", slice(1, 5))):
        qnorm = sum(F(x) for row in f["query_grams"]["full"][key] for x in row)
        scores = [sum(map(F, row[sl])) for row in f["dots"]["full"]]
        means = [sum(scores[i] for i in sets[k])/len(sets[k]) for k in GROUPS]
        assert psd(border(f["gram"], qnorm, means))
    earlier = [set()]
    for i, k in enumerate(GROUPS):
        s = sets[k]
        assert len(s) == f["rows_per_group"][i] > 0
        cost = min(len(s ^ a) for a in earlier) if i >= 3 else len(s)
        if i == 2 and s == sets["one_head"]:
            cost = 0
        assert cost == f["multiplied_rows"][i]
        earlier.append(s)
    return [sym(g) for g in f["parts"]]


def contrast(g, i, j, center):
    a, b, c = g[i][i], g[j][j], g[i][j]
    if center:
        a += g[0][0] - 2*g[i][0]
        b += g[0][0] - 2*g[j][0]
        c += g[0][0] - g[i][0] - g[j][0]
    assert min(a, b) > 0 and c*c <= a*b
    return a, b, c


def passes(a, b, c):
    return c >= 0 and 25*c*c >= 16*a*b


def schedule(rows, result):
    """A common rational scale certifies all vertices at once by AM-GM."""
    assert result["defined"] and not result.get("cauchy_violations")
    assert all(min(a, b) > 0 and c*c <= a*b for a, b, c in rows)
    if result["passes"]:
        left, right = [], []
        for a, b, c in rows:
            disc = sqrt(float(25*c*c - 16*a*b))
            left.append((5*float(c) - disc)/(4*float(a)))
            right.append((5*float(c) + disc)/(4*float(a)))
        t = F((max(left) + min(right))/2)
        assert t > 0 and all(2*(a*t*t + b) <= 5*c*t for a, b, c in rows)
        assert result["witness"] is None
    else:
        i, j = result["witness"]
        u, v = rows[i], rows[j]
        if i == j:
            assert not passes(*u)
        else:
            # Test the reported failing edge at its rational quadratic minimum.
            def margin(x):
                a, b, c = x
                return 25*c*c - 16*a*b
            delta = [b-a for a, b in zip(u, v)]
            t = (1 - (margin(v)-margin(u))/margin(delta))/2
            assert 0 < t < 1 and not passes(*(a+t*d for a, d in zip(u, delta)))


def nonnegative(p):
    """Test these specific homogeneous forms on the line via Bernstein bounds."""
    def interval(b, depth=0):
        if min(b) >= 0:
            return True
        if min(b[0], b[-1]) < 0:
            return False
        assert depth < 60, "inconclusive Bernstein subdivision"
        levels = [b]
        while len(levels[-1]) > 1:
            w = levels[-1]
            levels.append([(u+v)/2 for u, v in zip(w, w[1:])])
        return (interval([row[0] for row in levels], depth+1)
                and interval([row[-1] for row in reversed(levels)], depth+1))
    degree = len(p)-1
    return all(interval([s**j*F(x)/comb(degree, j) for j, x in enumerate(p)]) for s in (-1, 1))


def trace_pass(m, quota, common, distance, traces):
    """Test the two-group support condition at the realized or extreme intersections."""
    count1, count2 = quota
    a, b = (F(t, 16) - F(m, 64) for t in quota)
    if a*b <= 0 or distance == 0:
        return False
    groups = [(m, count1, count2), (64-m, 16-count1, 16-count2)]
    if common is None:
        bounds = [[max(0, s+t-n) for n, s, t in groups], [min(s, t) for n, s, t in groups]]
        return all(trace_pass(m, quota, v, distance, traces) for v in bounds)
    def form(x, y, z, scale):
        return scale*x, scale*y*F(8, 5), scale*z
    q = form(a*a, a*b, b*b, distance)
    u, v = [form(s*(n-s), n*r-s*t, t*(n-t), z/(256*n))
            for (n, s, t), r, z in zip(groups, common, traces)]
    diff = [x-y-z for x, y, z in zip(q, u, v)]
    h = [sum(diff[i]*diff[k-i]-4*u[i]*v[k-i] for i in range(3) if 0 <= k-i <= 2)
         for k in range(5)]
    return min(diff[0], diff[2], h[0], h[4]) > 0 and nonnegative(diff) and nonnegative(h)


def trace_data(p, g, sets, record):
    members = sets["matched"]
    m = len(members)
    assert 0 < m < 64
    d = (g[7][7]+g[0][0]-2*g[0][7]) * F(64, 64-m)**2
    other = (64**2*g[0][0]-128*m*g[0][7]+m*m*g[7][7])/(64-m)**2
    traces = [sum(F(p["full"]["rows"][j][0]) - z for j in group)
              for group, z in [(members, g[7][7]), (sets["pool"]-members, other)]]
    assert min(d, *traces) >= 0
    assert record == dict(m=m, mean_distance2=str(d), traces=list(map(str, traces)))
    return m, d, traces


def compare(p, f, row, key, orders, sets, parts, info):
    full = key.split("_")[0] + "_full"
    i, j = GROUPS.index(key), GROUPS.index(full)
    g = sym(f["gram"])
    metric, audited = f["metrics"][key], row["results"][key]
    assert metric == {k: audited[k] for k in ("rank", "raw", "centered", "passed")}
    rank = rank_result(orders[key], orders[full])
    assert rank == metric["rank"]
    if key == "one_head":
        assert rank == p["metrics"]["ranking"] and metric["passed"] == p["metrics"]["outcomes"]
    if key == "one_label":
        assert rank == p["metrics"]["label_only"]
    for field in ("raw", "centered"):
        center = field == "centered"
        a, b, c = contrast(g, i, j, center)
        close(float(c)/sqrt(float(a*b)), metric[field])
        if key == "one_head":
            close(metric[field], p["direction"][field])
        vertices = [contrast(z, i, j, center) for z in parts]
        total = tuple(map(sum, zip(*vertices)))
        assert passes(a, b, c) == passes(*total) == (metric[field] >= .8)
        mild = [tuple(x+26*y for x, y in zip(total, w)) for w in vertices]
        for rule, vs in [("all", vertices), ("ordinary", [total]), ("mild", mild)]:
            schedule(vs, audited["robust"][field][rule])
    ratio = min(a/max(g[i][i], g[0][0]), b/max(g[j][j], g[0][0]))
    assert audited["cancellation"] == dict(
        ratio=float(ratio), near=abs(metric["centered"]-.8), passed=passes(a,b,c), excess=0)
    assert metric["passed"] == dict(top=rank["overlap"] >= 12, order=rank["tau"] >= .5,
                                     direction=passes(a,b,c), joint=rank["overlap"] >= 12 and passes(a,b,c))
    m, d, traces = info
    pair = [sets[key], sets[full]]
    quota = [len(z & sets["matched"]) for z in pair]
    common = set.intersection(*pair)
    shared = [len(common & sets["matched"]), len(common - sets["matched"])]
    best = [min(m, 16)]*2
    fixed = trace_pass(m, quota, shared, d, traces)
    assert audited["trace"] == dict(valid=True, m=m, s=quota[0], t=quota[1], intersection=shared,
                                    fixed=fixed, fixed_wrong=fixed and not passes(a, b, c),
                                    quotas=trace_pass(m, quota, None, d, traces),
                                    label_first=trace_pass(m, best, None, d, traces),
                                    label_first_realized=quota == best)


def summary(key, rows, report):
    results = [r["results"][key] for r in rows]
    ranks = [x["rank"] for x in results]
    tasks = [row["name"] for row in rows]
    for field in ("raw", "centered", "tau", "recall", "overlap", "cancellation"):
        if field == "cancellation":
            data = [r["cancellation"]["ratio"] for r in results]
        else:
            data = [q[field] for q in (results if field in results[0] else ranks)]
        s = report[field]
        assert (s["defined"], s["min"], s["max"], s["median"]) == (26, min(data), max(data), median(data))
        close(s["mean"], mean(data))
    for field in ("top", "order", "direction", "joint"):
        missed = [t for t, x in zip(tasks, results) if not x["passed"][field]]
        assert report["misses"][field] == missed and report["outcomes"][field] == 26-len(missed)
        if field in ("top", "order"):
            assert report["passes_" + field] == 26-len(missed)
    for field in ("exact_set", "exact_order"):
        assert report[field] == sum(r[field] for r in ranks)
    for field in ("centered", "raw"):
        for rule in ("ordinary", "mild", "all"):
            tests = [x["robust"][field][rule]["passes"] for x in results]
            assert report["robust"][field][rule] == dict(
                defined=26, passed=sum(tests), violations=0,
                changed=sum(t != (x[field] >= .8) for x, t in zip(results, tests)))
    trace = report["trace"]
    assert trace["n"] == 26
    for field in ("quotas", "fixed", "fixed_wrong", "label_first", "label_first_realized"):
        assert trace[field] == sum(x["trace"][field] for x in results)
    print(key, *(report["outcomes"][q] for q in ("top", "order", "direction", "joint")),
          report["exact_set"], report["exact_order"],
          *(report["robust"]["centered"][k]["passed"] for k in ("all", "mild")),
          trace["fixed"], trace["quotas"])


def clocks(receipts, rows, supplement):
    key = "journal" if supplement else "chunks"
    setups, starts, resumed, repeats = {}, [], {}, []
    amounts, forward = Counter(), Counter()
    held = 0
    for r, row in zip(receipts, rows, strict=True):
        run, journal, index = r["run"], r[key], r["idx"]
        signature = run["first"], run["through"], run["setup_s"]
        assert 0 <= signature[0] <= index < signature[1] <= 26
        assert run["setup_s"] >= run["load_s"] + run["tokenizer_s"] + run["checks_s"] > 0
        if signature not in setups:
            assert signature[0] == index
            setups[signature] = run
            starts.append(index)
        assert starts[-1] == signature[0] and setups[signature] == run
        if supplement:
            names = ["query-1", "query-4"] + [f"{k}-{i:02}" for k in ("dot", "mean") for i in range(24)]
            outside = r["load_and_encode_s"] + r["verify_candidates_s"] + r["select_s"]
            outside += r["components_s"] + r["mask_s"] + r["verify_s"]
            assert row["setup_key"] == list(signature)
        else:
            which = sorted(METHODS, key=lambda k: k != r["first"])
            names = [k+"-"+s for k in which for s in ["query"]+[f"{i:02}" for i in range(16)]]
            names += ["base"] + [f"gram-{i:02}" for i in range(24)]
            outside = r["encode_s"] + r["verdict_s"]
        parts = journal["parts"]
        assert set(parts) == set(names) and journal["source"] == source("night_chunks.py")
        flags = [parts[n]["earlier"] for n in names]
        assert flags == sorted(flags, reverse=True) and all(type(v) is bool for v in flags)
        if sum(flags):
            resumed[index] = sum(flags)
        for z in parts.values():
            assert len(bytes.fromhex(z["digest"])) == 32 and min(z["current_s"], z["seconds"]) >= 0
            assert z["earlier"] or z["current_s"] >= z["seconds"]
        assert r["wall_s"] >= outside + fsum(z["current_s"] for z in parts.values())
        carried = fsum(z["seconds"] for z in parts.values() if z["earlier"])
        close(carried, journal["carried_s"])
        combined = r["wall_s"] + carried
        amounts.update(current=r["wall_s"], prior_pieces=carried, combined=combined)
        if supplement:
            assert r["candidate_factor_bytes"] == BYTES and r["digests_per_pass"] == 2*16*24
            t = dict(encoding=r["load_and_encode_s"], check_candidates=r["verify_candidates_s"],
                     components=r["components_s"], selection=r["select_s"], masks=r["mask_s"], verify=r["verify_s"])
            for q, n in zip(r["queries"], (1, 4), strict=True):
                fields = {k: q[k] for k in ("eval_s", "write_s", "gram_s")}
                assert sum(fields.values()) <= parts[f"query-{n}"]["seconds"]
                t.update({f"q{n}_"+k: v for k, v in fields.items()})
                grad = q["gradient"]
                assert grad["count"] == n and sum(v for k, v in grad.items() if k != "count") <= q["eval_s"]
                forward[f"q{n}"] += grad["forward"]
            for k in ("dot", "mean"):
                tm = r[k+"s_timing"]
                assert sum(tm.values()) <= fsum(v["seconds"] for n, v in parts.items() if n.startswith(k))
                t.update({k+"s_"+name: value for name, value in tm.items()})
            assert min(t.values()) >= 0 and sum(t.values()) <= combined
            t.update(reread_factors=2*BYTES)
            assert t | dict(current=r["wall_s"], prior_pieces=carried, combined=combined) == row["seconds"]
            amounts.update(t)
        else:
            assert journal["current"] == source("night_current.py") and r["direction"]["stored_bytes"] == BYTES
            assert r["direction"]["fingerprints"] == 768 and combined == row["primary_dependency"]
            retain = r["retention"]
            assert retain["source"] == source("night_keep.py") and retain["kept"]
            assert retain["previous"] == held and retain["bytes"] >= BYTES
            held += retain["bytes"]
            assert held <= retain["limit"] == 80*2**30
            amounts["retention"] += retain["review_s"]
            repeated = []
            for method in METHODS:
                z = r[method]
                assert len(z["samples"]) == 16
                assert z["query"]["query_source"] == source("night_exact.py")
                assert len(bytes.fromhex(z["query"]["factor_sha256"])) == 32
                if parts[method+"-query"]["earlier"] and not parts[method+"-15"]["earlier"]:
                    repeated.append(method)
                forward[method] += z["query"]["forward"]
                for j, s in enumerate(z["samples"]):
                    assert s["count"] == 4 and s["scored"] == list(range(4*j, 4*j+4))
                    forward[method] += s["forward"]
            assert repeated == [item["mode"] for item in journal["repeated_now"]]
            repeats += [(index, s["mode"], round(s["seconds"], 6)) for s in journal["repeated_now"]]
    setup = fsum(k[2] for k in setups)
    print(key, "resumed", len(resumed), "pieces", sum(resumed.values()), resumed)
    print(key, "wall carried combined setups setup_s",
          *(f"{amounts[k]:.6f}" for k in ("current", "prior_pieces", "combined")), len(setups), f"{setup:.6f}")
    print(key, "forward_s", {k: round(v, 6) for k, v in forward.items()})
    if not supplement:
        print("retained bytes", held, "review_s", round(amounts["retention"], 6), "repeated_now", repeats)
    else:
        assert min(resumed.values()) > 2
        print("factor bytes in arithmetic passes", 52*BYTES, "minimum validation", (26+len(resumed))*BYTES)
    return amounts, len(setups), setup


def witness(p, f):
    q = sym(f["query_grams"]["full"]["four"])
    raw = f["dots"]["full"][2]
    a = F(p["full"]["rows"][2][0])
    assert a == raw[3] == q[2][2]
    scale = 2**40
    x, y, z = a*scale, F(raw[1])*scale, q[0][0]*scale
    assert q[2][0]*scale == y-1
    assert (x, y, z) == (86627275867621312, -9638592384160028, 71300137124362376)
    m = [[x, x, y], [x, x, y-1], [y, y-1, z]]
    det = sum(m[0][j]*(m[1][(j+1)%3]*m[2][(j+2)%3] - m[2][(j+1)%3]*m[1][(j+2)%3])
              for j in range(3))
    assert det == -x and not psd(m)
    print("moral_scenarios candidate 2, query 2, query 0 scaled by 2^40", x, y, z, "det", det)


def main():
    path = A / "reports/four.json"
    report = read(path)
    assert digest(path) == "a921fae58c7ead61c3f79fc66760b10e3b873200b22f8bfbad2674ece105c612"
    draws = read(A / "plans/draws.json")
    assert digest(A / "plans/training.md") == draws["training_plan_sha256"]
    assert len(set(draws["final"] + draws["audit"] + draws["development"])) == 57
    assert len(draws["final"]) == report["scheduled"] == report["completed"] == 26 and report["probes"] == 130
    assert len(list((T / "four").glob("four-*.json"))) == len(list((T / "panels").glob("final-*.json"))) == 26
    pins = {n.targets[0].id: literal_eval(n.value) for n in parse((T / "night_data.py").read_text()).body
            if isinstance(n, Assign) and n.targets[0].id in ("REVISION", "DIGEST", "PANEL_SHA", "DRAW_SHA")}
    assert pins["DRAW_SHA"] == digest(A / "plans/draws.json")
    primary, four = [], []
    stats = dict(augmented=[], full=[], head=[], ties=[], alt=Counter())
    for j, (subject, row) in enumerate(zip(draws["final"], report["rows"], strict=True)):
        pp = T / f"panels/final-{j:02d}.json"
        ff = T / f"four/four-{j:02d}.json"
        p, f = read(pp), read(ff)
        primary.append(p)
        four.append(f)
        assert p["stage"] == "final" and p["first"] == METHODS[j % 2]
        assert p["idx"] == f["idx"] == row["idx"] == j
        assert p["subject"] == f["subject"] == row["name"] == subject
        assert row["digest"] == digest(ff) and row["canonical"] == f["canonical"] == digest(pp)
        assert p["run"]["seal"] == digest(T / "authorization.json")
        assert p["run"]["accept"] == read(T / "authorization.json")["accept"]
        assert row["peak"] == f["peak_kib"] <= 8388608
        for r, names, which, ids, n in [(p, PINS, "inputs", p["labels"], 65),
                                       (f, PINS | MORE, "query_inputs", f["query_labels"], 4)]:
            run, inp = r["run"], r[which]
            assert run["source"] == {name: source(name) for name in names}
            assert run["threads"] == 1 and run["num_params"] == 494032768 and run["batch"] == 4
            assert run["data_sha256"] == source("night_data.py") and run["guard_sha256"] == source("night_guard.py")
            for k, attr in zip(("revision", "checkpoint", "panels_sha256", "draw_sha256"),
                               ("REVISION", "DIGEST", "PANEL_SHA", "DRAW_SHA")):
                assert run[k] == pins[attr]
            assert len(ids) == inp["rows"] == n and set(ids) <= set(run["label_ids"])
            assert inp["answer_counts"] == {str(k): v for k, v in Counter(ids).items()}
            assert inp["input_tokens"] <= 64*n and 0 <= inp["truncated"] <= n
            assert inp["truncated"] <= inp["original_tokens"] - inp["input_tokens"]
            assert len(bytes.fromhex(inp["token_sha256"])) == 32
        for name in ("label_ids", "torch", "transformers"):
            assert p["run"][name] == f["run"][name] == primary[0]["run"][name]
        assert p["labels"][0] == f["query_labels"][0]
        assert row["query_label_counts"] == sorted(Counter(f["query_labels"]).values())
        # Reconcile the saved score terms to the measured candidate slots.
        full = p["full"]
        assert full["query"]["profile_source"] == source("night_layers.py")
        assert all(s["profile_source"] == source("night_layers.py") for s in full["samples"])
        cells = [full["query"]["components"]] + [
            v for k in (0, 1) for s in full["samples"] for v in s["components"][k]]
        def operands(mode):
            return [mode["query"]["norm2"]] + [r[k] for k in (0, 1) for r in mode["rows"]]
        for terms, head, ref in zip(cells, operands(p["head"]), operands(full), strict=True):
            assert len(terms) == 29 and terms[0] == head
            close(fsum(terms), ref)
        orders, sets = ranks(p, f, stats)
        assert row["multiplied"] == sum(f["multiplied_rows"]) and row["original_rows"] == sum(f["rows_per_group"])
        assert row["delta"] == f["choices"]["max_abs"] and row["agreement"] == f["compare_primary"]
        parts = gram_checks(p, f, sets)
        info = trace_data(p, sym(f["gram"]), sets, row["matched"])
        for key in CONTROLS:
            compare(p, f, row, key, orders, sets, parts, info)
    assert report["peak"] == max(x["peak_kib"] for x in four)
    print("paired finals", len(four), "truncated queries", sum(x["query_inputs"]["truncated"] for x in four))
    print("scores and common Gram cells identical", 26*64*2, 26*27*9)
    print("batch-first cosine max delta", *(f"{max(stats[k]):.10g}" for k in METHODS), "orders unchanged")
    print("top sets changed by averaging individual cosines", dict(stats["alt"]))
    print("four-query ties (index, mode, distinct, pairs)", stats["ties"])
    tied = four[14]
    assert tied["subject"] == "moral_scenarios" and tied["query_inputs"]["truncated"] == 4
    assert primary[14]["inputs"]["truncated"] == 65
    labels = primary[14]["labels"][1:]
    for mode in METHODS:
        assert len(set(zip(tied["choices"]["scores"][mode]["four"], labels))) == 4
    assert tied["metrics"]["four_head"]["rank"]["exact_order"]
    print("moral_scenarios group sizes", sorted(Counter(labels).values()))
    print("summed target rows and signed difference rows",
          sum(r["original_rows"] for r in report["rows"]), sum(r["multiplied"] for r in report["rows"]))
    print("control top Kendall centered joint exact_set exact_order centered_all centered_mild fixed quotas")
    for k in CONTROLS:
        summary(k, report["rows"], report["controls"][k])
    modes = [m for row in report["rows"] for m in row["results"].values()]
    print("minimum four_head distance to 0.8",
          min(row["results"]["four_head"]["cancellation"]["near"] for row in report["rows"]))
    print("minimum cancellation ratio", min(m["cancellation"]["ratio"] for m in modes),
          "minimum 0.8 distance", min(m["cancellation"]["near"] for m in modes))
    missed = four[16]
    s = missed["choices"]["sets"]
    a, b = set(s["four_head"]), set(s["four_full"])
    assert missed["subject"] == "computer_security" and len(set(missed["query_labels"])) == 4
    assert missed["choices"]["order"]["four_label"] == list(POSITIONS)
    print("computer_security intersection", sorted(a & b), "head only", sorted(a-b), "full only", sorted(b-a))
    for k in ("one_head", "four_head", "four_label"):
        m = missed["metrics"][k]
        print(k, m["rank"]["overlap"], m["rank"]["inversions"], m["rank"]["tau"], m["centered"], m["raw"])
    assert Counter((j, m) for j, m, _ in stats["augmented"]) == {(14, "full"): 35}
    print("PSD update matrices", 26*27, "with singleton or summed full query", 26*2)
    print("non-PSD augmented candidate matrices", len(stats["augmented"]), "of", 26*64*2,
          "all pass with relative diagonal addition 2^-40")
    witness(primary[14], four[14])
    original, _, _ = clocks(primary, report["rows"], False)
    extra, runs, setup = clocks(four, report["rows"], True)
    close(original["combined"], report["primary_dependency"])
    assert runs == report["setup_groups"]
    close(setup, report["setup_s"])
    assert set(extra) == set(report["seconds"])
    for k, v in extra.items():
        close(v, report["seconds"][k])
    print("additional query, validation, two numerical passes in seconds",
          *(round(sum(extra[k] for k in keys), 6) for keys in
            [[k for k in extra if k.startswith("q")], ["check_candidates"],
             ["dots_read_s", "dots_math_s"], ["means_read_s", "means_math_s"]]))
    print("peak_kib", report["peak"])
    print("PASS")


if __name__ == "__main__":
    main()
