"""Run from the project root with python3.11 -B, no project imports or network."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import comb as C, fsum, isclose, isfinite, nextafter, sqrt
from pathlib import Path
from statistics import fmean, median
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
A = Path("artifacts/tc-overnight")
P = "t/panels/"
N = range(64)
GROUPS = ["embedding", "small"] + [f"block_{i:02}" for i in range(24)]
MODES = ["head", "full"]
STAGES = ["development", "audit", "final"]


def read(path):
    return json.loads((A / path).read_bytes())


def sha(path):
    return sha256((A / path).read_bytes()).hexdigest()


def digest(s):
    assert len(s) == 64 and len(bytes.fromhex(s)) == 32


def close(x, y):
    assert isclose(x, y, rel_tol=2e-12, abs_tol=2e-11), (x, y)


def stats(data):
    return dict(mean=fmean(data), median=median(data), min=min(data), max=max(data), defined=len(data))


draw = read("plans/draws.json")
auth = read("t/authorization.json")
sel = read("reports/selection.json")
prov = read("reports/provenance.json")
layers = read("reports/layers.json")
summary = read("reports/layer-summary.json")
ctrl = read("t/development-gradient.json")
assert auth["draw_sha256"] == sha("plans/draws.json") == ctrl["draw_sha256"]
assert sha("plans/training.md") == draw["training_plan_sha256"]
assert [len(draw[s]) for s in STAGES] == [5, 26, 26]
assert draw["development"] == "abstract_algebra anatomy business_ethics machine_learning world_religions".split()
assert {t for s in STAGES for t in draw[s]} == set(draw["pilots"]) and len(draw["pilots"]) == 57
assert {f.name for f in (A/P).iterdir()} == {f"{s}-{i:02}.json" for s in STAGES for i in range(len(draw[s]))}
for p in draw["pilots"].values():
    assert sorted(p["order"]) == list(N)
    assert len(p["pairs"]) == 16 and all(0 <= a < b < 64 for a, b in p["pairs"])
assert len(auth["source"]) == 7
for name, pin in auth["source"].items():
    assert pin == sha(("checks/" if name in ["night_guard.py", "one_cpu.sh"] else "t/") + name)
assert ctrl["checkpoint"] == read("../tc-decision-sprint/c-capture.json")["checkpoint"]
assert ctrl["revision"] == "060db6499f32faf8b98477b0a26969ef7d8b9987"
assert ctrl["panels_sha256"] == "a27ff41ab8aa9d3f87d819a6ab528d41064d396a6bb56a9972cf2ecf6dcba041"
assert ctrl["driver"] == sha("t/verify_gradient.py") and ctrl["scorer"] == sha("t/night_score.py")


def contraction(g, x, y):
    return fsum(g[i][j] * a * b for i, a in enumerate(x) for j, b in enumerate(y))


def development():
    discrepancies = []
    for i, row in enumerate(ctrl["tied"]):
        close(fsum(row), ctrl["gram"][0][i][0])
    for c in ctrl["checks"]:
        assert c["actual"]["params"] == 494032768
        for i, name in enumerate(["embedding", "vectors", "linear"]):
            v = contraction(ctrl["gram"][i], c["weights"], c["weights"])
            d = abs(1 - c["actual"]["values"][name] / v)
            close(d, c["relative_errors"][i])
            discrepancies.append(d)
    assert len(discrepancies) == 15 and max(discrepancies) < 4.70e-6
    slab = read("t/development-slabs.json")
    assert slab["driver"] == sha("t/verify_tape.py") and slab["tape"] == sha("t/night_direction.py")
    masks = [[int(i in ids)/len(ids) for i in range(8)] for ids in (range(8), slab["left"], slab["right"])]
    errs = []
    for g, v in zip(slab["pair_parts"], slab["result"]["parts"], strict=True):
        for i, j in product(range(3), repeat=2):
            expected = contraction(g, masks[i], masks[j])
            errs.append(abs(v[i][j]-expected) / max(1e-7, abs(expected)))
    assert len(errs) == 234 and max(errs) < 1e-12
    print(f"Development 15 explicit norm comparisons max relative {max(discrepancies):.9g}, 234 aggregate cells max scaled {max(errs):.9g}")
    for file, idx in [("roundtrip", 0), ("current-replay", 4)]:
        old, new = read(P+f"development-{idx:02}.json"), read("t/"+file+".json")
        for field in ["subject", "metrics", "labels", "inputs"]:
            assert old[field] == new[field]
        for k in MODES:
            assert old[k]["query"]["norm2"] == new[k]["query"]["norm2"]
            assert old[k]["rows"] == new[k]["rows"] and old[k]["order"] == new[k]["order"]
        for field in ["gram", "parts", "raw", "centered"]:
            assert old["direction"][field] == new["direction"][field]
    ref = P+"development-01.json"
    for mode,count,n in [("memory",13,12),("journal",9,4),("collect",9,4)]:
        probe = read("t/probe-"+mode+".json")
        assert probe["ref"] == sha(ref) and probe["driver"] == sha("t/watch_allocator.py")
        assert probe["calls"] == count and probe["scores"] == read(ref)["full"]["rows"][:n]
        assert ("failed" in probe) == (mode != "memory")
    cpu = read("t/cpu-control.json")
    assert cpu["meta"]["driver"] == sha("t/check_cpu.py") and cpu["meta"]["reference"] == sha(ref)
    for trial in cpu["trials"]:
        assert trial["rows"] == read(ref)["head"]["rows"][:4] and trial["same_query"]
    print("Allocator controls, same CPU inputs and two accepted development replays checked")
    for idx in [1, 3]:
        f = P+f"development-{idx:02}.json"
        old, bad = read(f), read(f"t/rejected-{idx:02}.json")
        assert bad["reference"] == sha(f)
        def get(k, field):
            return sum((bad["segments"][k+f"-{i:02}"]["info"][field] for i in range(16)), [])
        gaps = []
        for k in MODES:
            scores = [r[2] for r in get(k, "rows")]
            assert sorted(N, key=lambda i: -scores[i]) == old[k]["order"]
            gaps.append(max(abs(a-b[2]) for a,b in zip(scores, old[k]["rows"], strict=True)))
        assert get("full", "folded") != [r[2] for r in get("head", "rows")]
        print(f"Rejected development {idx} retained ranks, mismatched folded head, max score shift {max(gaps):.9g}")


def hinge_bounds():
    """Recompute the two compressed graph bounds, vectorized over edge counts."""
    need = {64: {(32, 61), (29, 40)}}
    for i in range(64, 1, -1):
        need[i-1] = {(k, t) for j, r in need[i] if 2 <= j < i
                     for k, t in [(j, r), (j-1, r), (j-1, r-j+1)] if t > 0}
    zero = [0]*506
    prev = {}
    for i in range(1, 65):
        now = {}
        length = min(506, C(i, 2)+1)
        for j, r in need[i]:
            if j < 2:
                vals = [C(i, j)*r]*length
            elif j == i:
                vals = [max(0, r-m) for m in range(length)]
            else:
                omit = prev[j, r]
                add = prev[j-1, r]
                linked = prev.get((j-1, r-j+1), zero)
                isolated = [u+v for u,v in zip(omit, add)] + zero
                universal = [0]*(i-1) + [u+v for u,v in zip(omit, linked)]
                vals = list(map(max, isolated[:length], universal))
            assert len(vals) == length
            now[j, r] = vals
        prev = now
    return prev[32, 61][505], prev[29, 40][505]


def risks():
    b = F(C(26,6), C(52,6))
    assert b == F(sel["authorization"]["fixed_six_miss_bound"])
    assert 4*b == F(sel["authorization"]["simultaneous_false_bank_bound"]) < F(1,20)
    worst = max(F(sum(C(m, x)*C(16-m, 10-x)*C(m, y)*C(48-m, 22-y)
                      for x, y in product(range(11), range(23)) if x*y <= 1), C(16,10)*C(48,22))
                for m in range(5,17))
    assert worst == F(1189, 25662)
    pair = F(C(64,2)-505, C(64,2))**16
    bounds = hinge_bounds()
    assert bounds == (1185067062696872321, 613282303474048184)
    fit = [(h, C(16,h)*C(48,29-h)) for h in range(7,11)]
    w = sum(t for _,t in fit)
    for fn, ceiling in [(lambda h:F(C(h,2),45),646), (lambda h:F(C(29-h,2),231),905),
                        (lambda h:F(h*(29-h),220),764)]:
        assert sum(t*fn(h) for h,t in fit)/w <= F(ceiling,1000)
    gates = [worst, pair, F(bounds[0], 13*C(64,32)), F(bounds[1], 14*w)]
    assert max(gates) < F(1,20)
    print(f"One endpoint risk {b}, four endpoint union {4*b}")
    print("Per bad panel bounds rectangle, pairs, uniform, weighted", *(f"{float(v):.10f}" for v in gates))


def provenance(r, out, pr, running):
    s, i, name, run = r["stage"], r["idx"], r["subject"], r["run"]
    assert (out["stage"], out["idx"], out["task"]) == (s, i, name)
    assert (pr["idx"], pr["task"]) == (i, name)
    assert r["first"] == MODES[i%2] and run["first"] <= i < run["through"] <= len(draw[s])
    assert out["setup_group"] == [run[k] for k in ("first", "through", "setup_s")]
    for field in "label_ids revision checkpoint panels_sha256 draw_sha256 data_sha256 guard_sha256 torch transformers threads num_params".split():
        assert run[field] == ctrl[field]
    assert run["source"] == auth["source"] and run["batch"] == 4 and run["threads"] == 1
    assert out["inputs"] == r["inputs"] and len(r["labels"]) == r["inputs"]["rows"] == 65
    assert set(r["labels"]) <= set(run["label_ids"]) and len(set(run["label_ids"])) == 4
    assert r["inputs"]["answer_counts"] == Counter(map(str, r["labels"]))
    digest(r["inputs"]["token_sha256"])
    final = s == "final"
    if final:
        assert run["seal"] == sha("t/authorization.json") and run["accept"] == auth["accept"]
        keep = r["retention"]
        assert keep["source"] == sha("t/night_keep.py") and keep["previous"] == running
        assert keep["bytes"] == pr["retained"] > 0 and keep["kept"]
        assert running + keep["bytes"] <= keep["limit"] == 80*(2**30)
    else:
        assert "seal" not in run and "accept" not in run and not pr["retained"]
    kind = "digest" if final or (s == "audit" and i >= 23) else (
        "raw" if s == "development" else "pair" if i < 10 else "inprocess")
    assert kind == pr["scorer"]
    check = 0
    for mode in MODES:
        v = r[mode]
        batches = v["samples"]
        assert [b["scored"] for b in batches] == [list(range(j,j+4)) for j in range(0,64,4)]
        assert all(b["count"] == 4 for b in batches) and v["query"]["count"] == 1
        close(v["elapsed_s"] - fsum(b["audit"] for b in batches), v["selection_s"])
        close(out["seconds"][mode], v["selection_s"])
        assert v["selection_s"] >= v["query"]["wall"] + fsum(b["wall"] for b in batches)
        q = v["query"]
        assert ("factor_sha256" in q) == (kind == "digest")
        if kind == "digest":
            assert q["query_source"] == sha("t/night_exact.py")
            digest(q["factor_sha256"])
            check += q["query_check_s"]
    close(pr["digest_s"], check)
    prior = 0
    if kind == "pair":
        cp = r["checkpoint"]
        assert cp["source"] == sha("t/night_resume.py")
        digest(cp["index_sha256"])
        assert pr["checkpoint_resume"] == cp["resumed"] == (i == 6)
        if cp["resumed"]:
            prior = cp["score_pair_s"] + cp["save_s"]
    if kind in ["inprocess", "digest"]:
        ch = r["chunks"]
        assert ch["current"] == sha("t/night_current.py") and ch["source"] == sha("t/night_chunks.py")
        steps = [f"{m}-{j}" for m in [r["first"], MODES[1-i%2]]
                 for j in ["query"]+[f"{k:02}" for k in range(16)]]
        steps += ["base"] + [f"gram-{j:02}" for j in range(24)]
        assert set(steps) == set(ch["parts"])
        saved = [k for k in steps if ch["parts"][k]["earlier"]]
        assert saved == steps[:len(saved)] and len(saved) == pr["earlier"]
        prior = fsum(ch["parts"][k]["seconds"] for k in saved)
        close(prior, ch["carried_s"])
        assert pr["repeats_here"] == ch["repeated_now"]
        partial = [m for m in MODES if 0 < sum(k.startswith(m) for k in saved) < 17]
        assert partial == [x["mode"] for x in pr["repeats_here"]]
        assert not partial or (kind == "digest" and final and i == 3)
    if prior:
        print(f"Carry {s}-{i:02} {prior:.6f} s, parts {pr['earlier']}, pair {pr['checkpoint_resume']}, repeat {pr['repeats_here']}")
    t = out["seconds"]
    close(t["prior_saved"], prior)
    close(t["combined"], r["wall_s"] + prior)
    close(t["encode"], r["encode_s"])
    close(t["direction"], r["direction"]["finish_s"])
    close(t["full_extra"], r["full"]["audit_s"])
    return running + pr["retained"]


def compare(a, b):
    ranks = {u: j for j, u in enumerate(b)}
    d = sum(ranks[i] > ranks[j] for i,j in combinations(a, 2))
    hits = len(set(a[:16]) & set(b[:16]))
    return dict(overlap=hits, exact_set=hits==16, inversions=d, exact_order=a==b,
                recall=hits/16, tau=1-d/1008, scores_at_equal_rank=sum(ranks[u]==i for i,u in enumerate(a)))


def gates(head, full, pilot):
    h, f = [dict(zip(rank, N, strict=True)) for rank in (head, full)]
    def disagreements(pairs):
        return sum((h[i]-h[j])*(f[i]-f[j]) < 0 for i,j in pairs)
    pairs = pilot["pairs"]
    n = len(set(sum(pairs, [])))
    d = disagreements(pairs)
    priority = pilot["order"]
    u = disagreements(combinations(priority[:32], 2))
    p = sorted(head[:16], key=priority.index)[:10]
    q = sorted(head[16:], key=priority.index)[:22]
    x, y = (disagreements(combinations(v,2)) for v in (p,q))
    z = disagreements(product(p,q))
    w = 646*x + 905*y + 764*z
    return dict(rectangle=dict(crossings=z, probes=32, approve=z<=1),
                pairs=dict(discordant=d, probes=n, approve=d==0),
                uniform=dict(discordant=u, probes=32, approve=u<=48),
                weighted=dict(components=[x,y,z], statistic=w, probes=32, approve=w<=26000))


def charges(policy, rule):
    folded = policy in ["pairs", "uniform"]
    n = rule["probes"]
    full = [n] if rule["approve"] else [n,64-n]
    head = (64-n if rule["approve"] else 0) if folded else 64
    def pad(z):
        return z + (-z)%4
    return dict(full_query=1, full_pilot=n, full_fallback=sum(full[1:]), physical_full=sum(map(pad, full)),
                head_query=int(not folded), folded_head=n if folded else 0, head_only=head, physical_head=pad(head))


def update(g, centered):
    def dot(i, j):
        return (F(g[i][j])+F(g[j][i]))/2
    def element(i, j):
        return dot(i,j) - centered*(dot(i,0) + dot(0,j) - dot(0,0))
    return element(1,1), element(2,2), element(1,2)


def direction(r, out, pr):
    v = r["direction"]
    g = v["gram"]
    assert len(v["parts"]) == 26 and v["fingerprints"] == 768
    # All principal minors of the symmetrized dyadic 3x3 Gram matrices.
    for t in [g, *v["parts"]]:
        a,b,c = [F(t[j][j]) for j in range(3)]
        x,y,z = [(F(t[i][j])+F(t[j][i]))/2 for i,j in combinations(range(3),2)]
        assert min(a,b,c,a*b-x*x,a*c-y*y,b*c-z*z) >= 0
        assert a*b*c + 2*x*y*z >= a*z*z + b*y*y + c*x*x
    for i,j in product(range(3), repeat=2):
        close(fsum(u[i][j] for u in v["parts"]), g[i][j])
        close(g[i][j], g[j][i])
    for k,t in zip(GROUPS, v["parts"], strict=True):
        a,b,c = update(t, 1)
        x = out["components"][k]
        for label,z in [("head2",a), ("full2",b), ("cross",c), ("distance2",a+b-2*c)]:
            close(x[label], float(z))
    for m, center in [("raw",0), ("centered",1)]:
        a,b,c = update(g, center)
        assert min(a,b) > 0 and c*c <= a*b
        score = float(c)/sqrt(float(a*b))
        close(score, v[m])
        assert v[m] == out[m]
        assert (v[m] >= .8) == (c>=0 and 25*c*c>=16*a*b)
    close(pr["ratio"], float(min(a/max(g[0][0],g[1][1]), b/max(g[0][0],g[2][2]))))
    close(pr["near"], abs(v["centered"]-.8))
    assert pr["passed"] == (c>=0 and 25*c*c>=16*a*b)
    return pr["passed"]


def panel(s, i, r, out, pr):
    name = draw[s][i]
    assert (r["subject"], r["stage"], r["idx"]) == (name, s, i)
    labels = r["labels"]
    matched = {j for j in N if labels[j+1] == labels[0]}
    m = len(matched)
    assert m == out["matching_labels"] == r["metrics"]["matching_labels"]
    separation = []
    ranks = []
    for mode in MODES:
        scores = r[mode]
        q = scores["query"]["norm2"]
        assert q > 0 and isfinite(q) and len(scores["rows"]) == 64
        for n,d,x in scores["rows"]:
            assert n > 0 and all(map(isfinite, [n,d,x])) and abs(x)<=1
            assert abs(x-d/sqrt(n*q)) < 1e-14
        numbers = [x[2] for x in scores["rows"]]
        order = sorted(N, key=lambda j: -numbers[j])
        assert order == scores["order"] and numbers[order[15]] > numbers[order[16]]
        assert len(set(order[:16]) & matched) == out["labels_in_top"][mode] == min(16,m)
        separation.append(set(order[:m]) == matched)
        ranks.append(order)
        ties = sum(C(k,2) for k in Counter(numbers).values())
        if ties:
            print(f"Ties {name} {mode} distinct {len(set(numbers))} tied pairs {ties}")
        if name == "moral_scenarios":
            assert len(set(map(tuple,scores["rows"]))) == len(set(numbers)) == 4
            assert len(set(zip(numbers, labels[1:]))) == 4
    head, full = ranks
    proposal = sorted(N, key=lambda j: j not in matched)
    for k,z in [("ranking",head), ("label_only",proposal)]:
        assert compare(z, full) == r["metrics"][k] == out[k]
    if name == "moral_scenarios":
        # A constructed sensitivity check. Shift only the scalar head
        # scores, leaving the recorded experiment and thresholds intact.
        assert r["inputs"]["truncated"] == 65
        orig = [v[2] for v in r["head"]["rows"]]
        seen, changed = {}, orig.copy()
        for j in reversed(N):
            x = orig[j]
            seen[x] = changed[j] = nextafter(seen.get(x,x), -1.)
        shifted = compare(sorted(N, key=lambda j: -changed[j]), full)
        error = max(abs(x-y) for x,y in zip(orig,changed))
        assert error < 1.78e-15 and shifted["exact_set"] and shifted["inversions"] == 697
        print(f"Constructed change {error:.8g}, inversions 210 to 697, Kendall {shifted['tau']:.9f}")
    d = direction(r, out, pr)
    top = out["ranking"]["overlap"] >= 12
    ok = dict(top=top, order=out["ranking"]["tau"]>=.5, direction=d, joint=top and d)
    assert r["metrics"]["outcomes"] == out["outcomes"] == ok
    tests = gates(head, full, draw["pilots"][name])
    assert tests == out["gates"] and {k:tests[k] for k in ("pairs","rectangle")} == r["metrics"]["tests"]
    assert {k:charges(k,v) for k,v in tests.items()} == out["calls"]
    if not all(ok.values()):
        print(f"Miss {name} m {m}, hits {out['ranking']['overlap']}, discordant {out['ranking']['inversions']}, "
              f"centered {out['centered']:.8f}, rectangle crossings {tests['rectangle']['crossings']}")
    return [*separation, 12 <= m <= 20, m == 16]


def check_risk(rows, target, issued, report):
    failures = [r["task"] for r in rows if not r["outcomes"][target]]
    wrong = [r["task"] for r in issued if r["task"] in failures]
    n, a, w = len(rows), len(issued), len(wrong)
    expected = dict(target=target, attempts=n, assured=a, fallback=n-a, wrong=w, wrong_tasks=wrong,
                    head_failures=failures, coverage=a/n, wrong_per_attempt=w/n, wrong_given_pass=w/a if a else None)
    assert expected.items() <= report.items()


def stage(s):
    rows, z, vp = sel["rows"][s], sel["summary"][s], prov[s]
    assert len(rows) == len(draw[s]) == z["n"] == vp["n"] == len(vp["rows"])
    extra, retained, costs = [], 0, Counter()
    for i, out in enumerate(rows):
        path = P+f"{s}-{i:02}.json"
        assert out["sha256"] == sha(path)
        raw, pr = read(path), vp["rows"][i]
        retained = provenance(raw, out, pr, retained)
        extra.append(panel(s,i,raw,out,pr))
        costs.update(out["seconds"])
    assert retained == vp["retained"] and dict(costs) == z["seconds"]
    setups = set(tuple(r["setup_group"]) for r in rows)
    assert len(setups) == z["setups"] and fsum(t[2] for t in setups) == z["setup_s"]
    assert vp["cancellation"] == stats([p["ratio"] for p in vp["rows"]])
    assert vp["dist_to_cutoff"] == stats([p["near"] for p in vp["rows"]])
    assert z["truncated"] == sum(r["inputs"]["truncated"] for r in rows)
    for label, source in [("rank","ranking"), ("labels","label_only")]:
        a = [r[source] for r in rows]
        v = z[label]
        for k in ("tau","recall","overlap"):
            assert v[k] == stats([t[k] for t in a])
        for k in ("exact_order","exact_set"):
            assert v[k] == sum(t[k] for t in a)
        assert v["passes_top"] == sum(t["overlap"]>=12 for t in a)
        assert v["passes_order"] == sum(t["tau"]>=.5 for t in a)
    for field in ("head2","full2","distance2"):
        totals = {k:fsum(r["components"][k][field] for r in rows) for k in GROUPS}
        for k,value in totals.items():
            close(z["components_sums"][k][field], value)
            close(z["component_shares"][k][field], value/fsum(totals.values()))
    for field in ("raw","centered"):
        assert z[field] == stats([r[field] for r in rows])
    print(s, len(rows), "all matches first head/full, count forces recall/exact", *map(sum,zip(*extra)))
    print(f"Truncated {z['truncated']}/{len(rows)*65}, centered min {z['centered']['min']:.8f}, raw min {z['raw']['min']:.8f}")
    outside = [r for r in rows if not 12 <= r["matching_labels"] <= 20]
    print("Among", len(outside), "without forced recall, head/label reach 12",
          *(sum(x[k]["overlap"]>=12 for x in outside) for k in ["ranking","label_only"]))
    emb = z["component_shares"]["embedding"]
    print("Tied share of centered head norm squared, centered full norm squared, distance squared",
          *(f"{emb[k]:.8f}" for k in ("head2", "full2", "distance2")))
    for k,v in z["head_always"].items():
        check_risk(rows, k, rows, v)
    for k in ("rank", "labels"):
        v = z[k]
        print(k, "hits, Kendall, sets, exact orders", v["passes_top"], v["passes_order"], v["exact_set"], v["exact_order"],
              "mean recall, tau", f"{v['recall']['mean']:.7f}", f"{v['tau']['mean']:.7f}")
    for k,v in z["sampling"].items():
        issued = [r for r in rows if r["gates"][k]["approve"]]
        check_risk(rows, "top" if k=="rectangle" else "order", issued, v)
        totals = Counter()
        for r in rows:
            totals.update(r["calls"][k])
        assert dict(totals) == v["calls"]
        print(k, "pass, fallback, wrong, full candidates logical/physical, head physical",
              len(issued), v["fallback"], v["wrong"], totals["full_pilot"]+totals["full_fallback"],
              totals["physical_full"], totals["physical_head"])
    return dict(costs)


def bank():
    stage("development")
    a = stage("audit")
    pilots = sel["rows"]["audit"]
    assert {r["task"]:r["sha256"] for r in pilots} == auth["pilots"]
    accept = {k:all(r["outcomes"][k] for r in pilots) for k in ["top","order","direction","joint"]}
    assert auth["accept"] == sel["authorization"]["accept"] == accept
    assert sha("t/authorization.json") == sel["authorization"]["sha256"]
    print("Audit authorizes", [k for k in accept if accept[k]])
    b = stage("final")
    rows = sel["rows"]["final"]
    base = a["encode"] + b["encode"] + a["full"] + b["full"]
    close(sel["full_52_seconds"], base)
    for k, allowed in accept.items():
        report = sel["bank"][k]
        check_risk(rows, k, rows if allowed else [], report)
        t = b["encode"] + b["head" if allowed else "full"]
        cost = a["combined"] + t
        close(report["final_seconds"], t)
        close(report["audit_and_final_seconds"], cost)
        close(report["audit_and_final_vs_full"], cost/base)
        print(f"Complete audit and {k} choice {cost:.6f} / {base:.6f} = {cost/base:.9f}")
    rank = a["encode"] + b["encode"] + a["full"] + a["head"] + b["head"]
    print(f"Ranking-only trace with separate head, excluding checks and overhead {rank:.6f} / {base:.6f} = {rank/base:.9f}")
    for s in ("audit","final"):
        u = sel["summary"][s]
        print(f"{s} recorded setup {u['setup_s']:.6f} observer {prov[s]['observer_s']:.6f} query digests {prov[s]['digest_s']:.6f}")


# Check layer reversals in the original metric coefficients. Split where
# either dot changes sign and test the discriminant of the signed cubic.
def loses(row, strict):
    a,b,p,q = row
    return p*abs(p)*b - q*abs(q)*a < strict


def fails_edge(u, v, strict):
    a,b,p,q = u
    c,d,r,s = v
    if min(p,r) >= 0 and max(q,s) <= 0:
        return False
    for k in (2,3):
        if u[k]*v[k] < 0:
            cut = tuple(x*abs(v[k]) + y*abs(u[k]) for x,y in zip(u,v))
            return loses(cut, strict) or fails_edge(u, cut, strict) or fails_edge(cut, v, strict)
    coeff = [p*p*b-q*q*a, p*p*d+2*p*r*b-q*q*c-2*q*s*a,
             r*r*b+2*p*r*d-s*s*a-2*q*s*c, r*r*d-s*s*c]
    if max(p,q,r,s) <= 0:
        coeff = [-x for x in coeff]
    else:
        assert min(p,q,r,s) >= 0
    if min(coeff) >= 0:
        return False
    while coeff[0] == 0:
        coeff.pop(0)
    while coeff[-1] == 0:
        coeff.pop()
    if min(coeff[0], coeff[-1]) < 0:
        return True
    # Positive outer coefficients and some negative middle coefficient.
    # A cubic has a negative root. If all roots are real, the other two
    # must be positive. A repeated positive root only loses a strict test.
    if len(coeff) == 3:
        x,y,z = coeff
        disc = y*y - 4*x*z
    else:
        x,y,z,w = coeff
        disc = 18*x*y*z*w - 4*y**3*w + y*y*z*z - 4*x*z**3 - 27*x*x*w*w
    return disc > 0 or (disc == 0 and strict)


def reversal(rows, strict):
    if any(loses(z, strict) for z in rows):
        return 1
    # For fixed norm ratio t^2 the target p-q*t is linear. A minimum
    # under the two norm constraints occurs on at most two vertices.
    lo = hi = rows[0]
    for z in rows[1:]:
        if z[0]*hi[1] > hi[0]*z[1]:
            hi = z
        if z[0]*lo[1] < lo[0]*z[1]:
            lo = z
    for u in rows:
        p,q = u[2:]
        # An edge can only fail if a ratio at one endpoint makes the
        # other endpoint's linear form fail.
        if not loses((hi if q>=0 else lo)[:2] + (p,q), strict):
            continue
        for v in rows:
            if loses(v[:2]+(p,q), strict) and fails_edge(u, v, strict):
                return 2
    return 0


def robust(cols, h, report):
    assert all(min(z[:65])>0 for z in cols)
    pos = dict(zip(h,N))
    count, interior = 0, 0
    graph = [0]*16
    for x,y in combinations(N, 2):
        i,j = h[x], h[y]
        rows = [(z[i+1],z[j+1],z[i+65],z[j+65]) for z in cols]
        t = reversal(rows, i>j)
        count += bool(t)
        interior += t == 2
        if t and x<16<=y:
            graph[x] |= 1 << (y-16)
    for i,j,u,v in report["first_failures"]:
        assert pos[i] < pos[j]
        a,b = [(z[i+1],z[j+1],z[i+65],z[j+65]) for z in (cols[u],cols[v])]
        assert loses(a,i>j) if u==v else fails_edge(a,b,i>j)
    subsets = [(1<<48)-1]
    for mask in graph:
        subsets += [m & mask for m in subsets]
    best = max(min(i.bit_count(),m.bit_count()) for i,m in enumerate(subsets))
    assert report["defined"] and report["possible"] == count and report["interior_only"] == interior
    assert [int(v,16) for v in report["edges_hex"]] == graph
    assert report["cross"] == sum(m.bit_count() for m in graph)
    assert report["max_displaced"] == best and report["top"] == (best<=4)
    assert report["order"] == (count<=504) and report["tau_floor"] == 1-count/1008
    assert report["recall_floor"] == 1-best/16 and report["exact_set"] == (best==0)
    assert report["exact_order"] == (count==0)


def align(vertices, report):
    """Disprove by vertex or give one rational scale valid on the whole cone."""
    assert report["defined"] and not report.get("cauchy_violations", 0)
    failures, lower, upper = [], [], []
    for i, (a,b,c) in enumerate(vertices):
        assert min(a,b)>0 and c*c<=a*b
        d = 25*c*c-16*a*b
        if c<0 or d<0:
            failures.append(i)
        else:
            lower.append((5*float(c) - sqrt(float(d)))/(4*float(a)))
            upper.append((5*float(c) + sqrt(float(d)))/(4*float(a)))
    if failures:
        assert not report["passes"] and report["witness"] == [failures[0]]*2
    else:
        t = F((max(lower)+min(upper))/2)
        assert t>0 and all(2*(a*t*t+b) <= 5*c*t for a,b,c in vertices)
        assert report["passes"] and report["witness"] is None


def schedules(cols, name):
    total = tuple(map(sum, zip(*cols)))
    if name == "ordinary":
        return [total]
    if name == "mild":
        return [tuple(a+26*b for a,b in zip(total, col)) for col in cols]
    return cols


def depth(i):
    r = read(P+f"final-{i:02}.json")
    l, pr = layers[i], prov["final"]["rows"][i]
    assert l["subject"] == draw["final"][i] and l["panel"] == sel["rows"]["final"][i]["sha256"]
    f,h = r["full"], r["head"]
    q, blocks = f["query"], f["samples"]
    assert all(z["profile_source"] == sha("t/night_layers.py") for z in [q,*blocks])
    parts = [q["components"]] + [v for j in (0,1) for b in blocks for v in b["components"][j]]
    assert len(parts) == 129 and all(len(z) == 29 for z in parts)
    close(sum(z["observer_s"] for z in [q,*blocks]), l["observer_s"])
    assert pr["observer_s"] == l["observer_s"]
    def values(k):
        return [k["query"]["norm2"]] + [z[j] for j in (0,1) for z in k["rows"]]
    assert [p[0] for p in parts] == values(h)
    err = max(float(abs(sum(map(F,p))-F(v))/F(max(1,abs(v)))) for p,v in zip(parts,values(f)))
    assert err == l["reduction_error"] == pr["sum_error"] and err < 1e-12
    bits = max(v.as_integer_ratio()[1].bit_length() for p in parts for v in p)
    exact = [[int(v*(1<<bits)) for v in p] for p in parts]
    cols = list(zip(*([sum(p[:4]), *p[4:]] for p in exact)))
    assert all(z[j+65]**2 <= z[0]*z[j+1] for z in cols for j in N)
    assert l["scalar_cauchy_violations"] == 0
    def rank(z, group, name):
        assert min(z[:65]) > 0
        keys = [F(z[65+j]*abs(z[65+j]), z[j+1]) for j in N]
        order = sorted(N, key=keys.__getitem__, reverse=True)
        matches = sum(r["labels"][j+1]==r["labels"][0] for j in order[:16])
        for suffix, ref in [("",f), ("_head",h)]:
            actual = dict(compare(order, ref["order"]), matching=matches)
            assert actual == l[group+suffix][name]
        return order
    total, = schedules(cols,"ordinary")
    assert rank(total, "through", "tied") == f["order"] and l["same_full"]
    out = [p[0] for p in exact]
    assert rank(out, "through", "readout") == h["order"] and l["same_head"]
    for j in reversed(range(1,26)):
        out = [a+b for a,b in zip(out, cols[j])]
        rank(out, "through", f"through_{j-2:02}" if j>1 else "plus_small")
    for name, col in zip(GROUPS,cols,strict=True):
        rank(col, "solo", name)
        rank([u-v for u,v in zip(total,col)], "omit", name)
    for family in ["all","mild"]:
        robust(schedules(cols,family), h["order"], l[family])
    for key,center in [("centered",1),("raw",0)]:
        triples = [update(g, center) for g in r["direction"]["parts"]]
        for family in ["ordinary","all","mild"]:
            align(schedules(triples,family),l["updates"][key][family])


def profiles():
    assert len(layers) == summary["total"] == summary["planned"] == 26
    for i in range(26):
        depth(i)
    assert not summary["full_difference"] and not summary["head_difference"]
    assert summary["worst_reduction"] == max(l["reduction_error"] for l in layers)
    assert summary["scalar_cauchy_violations"] == 0
    close(summary["copy_s"], fsum(l["observer_s"] for l in layers))
    print("Worst layer sum discrepancy", summary["worst_reduction"])
    for group, decisions in summary["profiles"].items():
        assert len(decisions) == (27 if group.startswith("through") else 26)
        for name,d in decisions.items():
            rs = [l[group][name] for l in layers]
            assert d["defined"] == 26 and d["sets"] == sum(r["exact_set"] for r in rs)
            assert d["orders"] == sum(r["exact_order"] for r in rs)
            assert d["top"] == sum(r["overlap"]>=12 for r in rs)
            assert d["kendall"] == sum(r["inversions"]<=504 for r in rs)
            for k in ["matching","recall","tau"]:
                assert d[k] == stats([r[k]/16 if k=="matching" else r[k] for r in rs])
    for family, d in summary["rank"].items():
        assert d["defined"] == 26
        for metric in ["exact_order", "exact_set", "order", "top"]:
            ids = [l["subject"] for l in layers if l[family][metric]]
            assert d[metric] == len(ids) and d["by_subject"][metric] == ids
        assert d["total_interior_only"] == sum(l[family]["interior_only"] for l in layers)
        for k in ("possible","cross","interior_only","max_displaced","tau_floor","recall_floor"):
            assert d[k] == stats([l[family][k] for l in layers])
        print(family, "top, Kendall, exact sets, exact orders, interior-only reversals",
              *[d[k] for k in ["top","order","exact_set","exact_order","total_interior_only"]])
    for mode, tests in summary["update"].items():
        for family, d in tests.items():
            sub = [l["subject"] for l in layers if not l["updates"][mode][family]["passes"]]
            assert d["defined"] == 26 and d["passes"] == 26-len(sub)
            assert d["subcritical"] == sub and d["differs"] == len(sub)
            assert d["violations"] == d["only_interior"] == 0
            print(mode, family, "passes", d["passes"])
    print("Checked 104832 pair-family tests and 156 fixed-set update tests")


if __name__ == "__main__":
    development()
    risks()
    bank()
    profiles()
    print("All independent checks passed")

