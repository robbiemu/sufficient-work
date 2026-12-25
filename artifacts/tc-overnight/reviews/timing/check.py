"""Check the standalone timing report from the repository root using only saved receipts."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, groupby, product
import json
from math import fsum, isclose, isfinite, sqrt
from pathlib import Path
from statistics import median

if not __debug__:
    raise RuntimeError("This check requires assertions")

ROOT = Path("artifacts/tc-overnight")
T = ROOT / "t"
PLAN = ROOT / "plans"
TIMES = T / "timings"
METHODS = ("full", "head", "rectangle", "weighted", "pairs", "uniform")
KINDS = METHODS[:2]
IDS = list(range(64))
SLOTS = list(product(range(2), range(8)))
REPORT = ROOT / "reports/timing.json"


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def unique(pairs):
    result = dict(pairs)
    assert len(result) == len(pairs)
    return result


def read(p):
    return json.loads(p.read_bytes(), object_pairs_hook=unique)


def compare(a, b, field=""):
    """Allow only roundoff from different aggregation orders."""
    if isinstance(b, dict):
        assert set(a) == set(b), field
        for k in b:
            compare(a[k], b[k], field + "/" + k)
    elif isinstance(b, list):
        for j, (x, y) in enumerate(zip(a, b, strict=True)):
            compare(x, y, field + "/" + str(j))
    elif isinstance(b, float):
        assert type(a) in (int, float) and isclose(a, b, rel_tol=2e-14, abs_tol=1e-13), (field, a, b)
    else:
        assert type(a) is type(b) and a == b, (field, a, b)


def positive(x):
    assert type(x) in (float, int) and isfinite(x) and x > 0
    return x


assert digest(REPORT) == "71dcf8db63d95a74d3588e2ec3cd35e54bb3bf0280ba322be0c0d4e355af2796"
draws = read(PLAN / "draws.json")
assert draws["training_plan_sha256"] == digest(PLAN / "training.md")
stages = [draws[k] for k in ("development", "audit", "final")]
assert list(map(len, stages)) == [5, 26, 26]
assert set(sum(stages, [])) == set(draws["pilots"]) and len(draws["pilots"]) == 57
for d in draws["pilots"].values():
    assert sorted(d["order"]) == IDS and len(d["pairs"]) == 16
    assert all(0 <= i < j < 64 for i, j in d["pairs"])

# Cross-check the schedule, deployment code and reference files against the earlier review.
earlier = ROOT / "reviews/standalone/manifest.sha256"
bound = {s: h for h, s in (line.split() for line in earlier.read_text().splitlines())}
source = {p.name: digest(p) for p in (
    T / "night_panel.py", T / "night_data.py", T / "night_score.py", T / "night_metrics.py",
    T / "night_direction.py", ROOT / "checks/night_guard.py", ROOT / "checks/one_cpu.sh")}
panels = [T / f"panels/audit-{i:02d}.json" for i in range(8)]
for name in ("plans/training.md", "plans/selection-supplement.md", "plans/execution.md",
             "plans/draws.json", "t/night_deploy.py", "t/night_extra.py"):
    assert digest(ROOT / name) == bound[name]
for key, value in source.items():
    assert value == bound[("checks/" if key in ("one_cpu.sh", "night_guard.py") else "t/") + key]
seal = read(T / "authorization.json")
assert seal["draw_sha256"] == digest(PLAN / "draws.json") and seal["source"] == source
assert set(seal["pilots"]) == set(draws["audit"])
base = read(T / "development-gradient.json")
assert base["checkpoint"] == read(ROOT.parent / "tc-decision-sprint/c-capture.json")["checkpoint"]
assert base["scorer"] == source["night_score.py"]
pins = dict(checkpoint=base["checkpoint"], revision="060db6499f32faf8b98477b0a26969ef7d8b9987",
            panels_sha256="a27ff41ab8aa9d3f87d819a6ab528d41064d396a6bb56a9972cf2ecf6dcba041",
            draw_sha256=seal["draw_sha256"], data_sha256=source["night_data.py"],
            guard_sha256=source["night_guard.py"], threads=1, label_ids=[362, 425, 356, 422],
            num_params=494032768, torch="2.11.0+cpu", transformers="5.14.1")
assert all(base[k] == v for k, v in pins.items())
pins["source"] = source


def ranking(scores):
    return sorted(scores, key=lambda i: (-scores[i], i))


def reference(i):
    path = panels[i]
    p = read(path)
    subject = draws["audit"][i]
    assert digest(path) == bound[str(path.relative_to(ROOT))] == seal["pilots"][subject]
    assert (p["stage"], p["idx"], p["subject"]) == ("audit", i, subject)
    assert all(p["run"][k] == v for k, v in pins.items()) and p["run"]["batch"] == 4
    inp, labels = p["inputs"], p["labels"]
    assert len(bytes.fromhex(inp["token_sha256"])) == 32 and inp["rows"] == len(labels) == 65
    assert set(labels) <= set(pins["label_ids"]) and inp["answer_counts"] == Counter(map(str, labels))
    assert 0 < inp["input_tokens"] <= min(65 * 64, inp["original_tokens"])
    assert 0 <= inp["truncated"] <= min(65, inp["original_tokens"] - inp["input_tokens"])
    scores = {}
    for k in KINDS:
        x = p[k]
        q = positive(x["query"]["norm2"])
        assert len(x["rows"]) == 64 and x["query"]["count"] == 1
        scores[k] = {}
        for j, (norm, dot, cosine) in enumerate(x["rows"]):
            assert isfinite(dot) and abs(cosine) <= 1
            assert cosine == dot / sqrt(q * positive(norm))
            scores[k][j] = cosine
        assert ranking(scores[k]) == x["order"]
    h, f = (ranking(scores[k]) for k in ("head", "full"))
    hits = len(set(h[:16]) & set(f[:16]))
    inv = sum(f.index(a) > f.index(b) for a, b in combinations(h, 2))
    metrics = p["metrics"]
    computed = dict(inversions=inv, tau=1-2*inv/2016, overlap=hits, recall=hits/16,
                    exact_order=inv == 0, exact_set=hits == 16,
                    scores_at_equal_rank=sum(a == b for a, b in zip(h, f, strict=True)))
    assert metrics["ranking"] == computed
    assert metrics["outcomes"]["top"] is (hits >= 12)
    assert metrics["outcomes"]["order"] is (inv <= 504)
    return p, scores


def policy(method, d, available):
    """Use only the prescribed scores for a gate, deriving evidence from rank positions."""
    if method in KINDS:
        return None, []
    if method == "pairs":
        ids = sorted({v for pair in d["pairs"] for v in pair})
    elif method == "uniform":
        ids = d["order"][:32]
    else:
        top = set(ranking(available["head"])[:16])
        inside = [j for j in d["order"] if j in top][:10]
        outside = [j for j in d["order"] if j not in top][:22]
        ids = inside + outside
    h, f = (ranking({j: available[k][j] for j in ids}) for k in ("head", "full"))
    rh, rf = ({j: r for r, j in enumerate(order)} for order in (h, f))

    def count(pairs):
        return sum((rh[a] - rh[b]) * (rf[a] - rf[b]) < 0 for a, b in pairs)

    if method in ("pairs", "uniform"):
        bad = count(d["pairs"] if method == "pairs" else combinations(ids, 2))
        gate = dict(discordant=bad, approve=bad <= (0 if method == "pairs" else 48))
    else:
        z = count(product(inside, outside))
        assert z == sum(rf[a] > rf[b] for a, b in product(inside, outside))
        if method == "rectangle":
            gate = dict(crossings=z, approve=z <= 1)
        else:
            x, y = count(combinations(inside, 2)), count(combinations(outside, 2))
            stat = 646*x + 905*y + 764*z
            gate = dict(components=[x, y, z], statistic=stat, approve=stat <= 26000)
    return dict(gate, probes=len(ids)), ids


def wall(event, n):
    assert event["count"] == n
    fields = ["prepare", "forward", "reverse", "factors"] + (["contract"] if n == 4 else [])
    assert positive(event["wall"]) >= fsum(positive(event[k]) for k in fields)
    return event["wall"]


def receipt(path, rot, i, slot, name, panel, canonical):
    r = read(path)
    run = r["run"]
    assert (r["idx"], r["subject"], r["method"]) == (i, panel["subject"], name)
    assert r["panel"] == digest(panels[i])
    assert run["first"] <= i < run["through"] <= 8 and run["first"] >= 0
    assert run["rotation"] == rot and all(run[k] == v for k, v in pins.items())
    assert run["driver"] == digest(T / "night_deploy.py") and run["extra"] == digest(T / "night_extra.py")
    assert positive(run["setup_s"]) >= fsum(positive(run[k]) for k in ("checks_s", "load_s", "tokenizer_s"))
    assert 0 < r["peak_kib"] <= 8388608
    setup = [rot, run["first"], run["through"], run["setup_s"]]
    d = draws["pilots"][r["subject"]]
    gate, ids = policy(name, d, canonical)
    if name in ("rectangle", "pairs"):
        assert panel["metrics"]["tests"][name] == gate
    compare(r["gate"], gate)
    accepted = gate["approve"] if gate else name == "head"
    returning = "head" if accepted else "full"
    endpoint = "top" if name == "rectangle" else "order"
    wrong = bool(gate and accepted and not panel["metrics"]["outcomes"][endpoint])
    prior = name in ("uniform", "pairs")
    folded = ids if prior else []
    rest = sorted(set(IDS) - set(ids))
    # Each tuple describes one contiguous request before padding.
    if gate is None:
        expected = [(name, IDS, name)]
    elif prior:
        expected = [("full", ids, "pilot"), (returning, rest, "head" if accepted else "fallback")]
    else:
        expected = [("head", IDS, "head"), ("full", ids, "pilot")]
        if not accepted:
            expected.append(("full", rest, "fallback"))
    queries = {name} if gate is None else ({"full"} if prior else set(KINDS))
    assert set(r["queries"]) == queries
    times = dict(encode=positive(r["encode_s"]), gate=r["check_s"], select_ids=r["select_ids_s"],
                 head_query=0., full_query=0., head_batches=0., full_batches=0.,
                 pilot_batches=0., fallback_batches=0., auxiliary=0.)
    for key in ("gate", "select_ids"):
        assert positive(times[key]) if gate else times[key] == 0
    for k, q in r["queries"].items():
        assert q["norm2"] == panel[k]["query"]["norm2"]
        times[k + "_query"] = wall(q, 1)
    real = {"head": set(folded), "full": set()}
    physical = dict(head=0, full=0)
    for entry, (mode, selected, phase) in zip(r["log"], expected, strict=True):
        assert entry["mode"] == mode and entry["count"] == len(selected)
        assert len(entry["blocks"]) == (len(selected) + 3) // 4
        for j, block in enumerate(entry["blocks"]):
            logical = block["scored"]
            assert logical == selected[4*j:4*j+4] and real[mode].isdisjoint(logical)
            real[mode].update(logical)
            physical[mode] += 4
            times[phase + "_batches"] += wall(block, 4)
            times["auxiliary"] += positive(block["audit"])
    assert physical == r["physical"]
    actual = {}
    validation = r["validation"]
    for k in KINDS:
        assert set(r[k]) == set(map(str, real[k]))
        actual[k] = {int(j): v for j, v in r[k].items()}
        assert all(value.hex() == canonical[k][j].hex() for j, value in actual[k].items())
        assert ranking(actual[k]) == [j for j in ranking(canonical[k]) if j in real[k]]
        compare(validation[k], dict(changed=0, max_abs=0., same_restriction=True))
    assert policy(name, d, actual) == (gate, ids)
    assert r["using"] == validation["expected"] == returning
    assert ranking(actual[returning]) == r["ranking"] == ranking(canonical[returning])
    assert all(validation[k] is True for k in ("same_order", "same_method", "same_rule"))
    counts = dict(full_distinct=len(real["full"]), head_distinct=len(real["head"]),
                  full_evaluations=physical["full"] + int("full" in queries),
                  head_evaluations=physical["head"] + int("head" in queries),
                  pilot=len(ids), fallback=len(rest) if gate and not accepted else 0,
                  folded=len(folded))
    decision, elapsed = positive(r["decision_s"]), positive(r["elapsed_s"])
    times["other"] = decision - fsum(v for k, v in times.items() if k != "encode")
    assert times["other"] >= 0 and elapsed >= decision + times["encode"]
    result = dict(rot=rot, idx=i, slot=slot, name=name, subject=panel["subject"], setup=setup,
                  peak_kib=r["peak_kib"], digest=digest(path), delta=dict(full=0., head=0.),
                  elapsed=elapsed, decision=decision, verification=positive(validation["verification_s"]),
                  times=times, using=returning, wrong=wrong, physical=counts)
    return result, gate, run, len(queries), sum(len(call["blocks"]) for call in r["log"])


def stats(data):
    return dict(defined=len(data), mean=fsum(data)/len(data), median=median(data),
                min=min(data), max=max(data))


def summary(items):
    def totals(field):
        return {k: fsum(row[field][k] for row in items) for k in items[0][field]}

    return dict(n=len(items), changes=dict(head=0, full=0), max_abs=dict(head=0., full=0.),
                head_decisions=sum(row["using"] == "head" for row in items),
                wrong_individual=sum(row["wrong"] for row in items),
                physical={k: int(v) for k, v in totals("physical").items()}, times=totals("times"),
                **{k: fsum(row[k] for row in items) for k in ("elapsed", "decision", "verification")})


refs = [reference(i) for i in range(8)]
rows, by_key, gates, runs = [], {}, {}, {}
queries, batches = 0, 0
for rot, i in SLOTS:
    for slot in range(6):
        index = i + (5-slot if rot else slot)
        name = METHODS[index % 6]
        path = TIMES / f"timing-{rot}-{i:02d}-{name}.json"
        row, gate, run, nq, nb = receipt(path, rot, i, slot, name, *refs[i])
        queries += nq
        batches += nb
        rows.append(row)
        by_key[rot, i, name] = row
        assert gates.setdefault((i, name), gate) == gate
        assert runs.setdefault(tuple(row["setup"]), run) == run
assert len(list(TIMES.glob("*.json"))) == len(by_key) == 96
groups = [list(group) for _, group in groupby(rows, lambda r: r["setup"])]
assert len(groups) == len(runs) == 9
assert all(a["peak_kib"] <= b["peak_kib"] for g in groups for a, b in zip(g, g[1:]))
setup_times = [run["setup_s"] for run in runs.values()]
all_rows = summary(rows)
out = dict(receipts=len(rows), rotations=[0, 1], setup_groups=len(groups),
           setup_total_s=fsum(setup_times), setup_range=stats(setup_times),
           peak_kib=max(row["peak_kib"] for row in rows), rows=rows, measured=all_rows, methods={})


def time(key, method):
    return by_key[*key, method]["elapsed"]


def comparison(method, baseline):
    pair = [time(key, baseline) / time(key, method) for key in SLOTS]

    def total(name, i=None):
        return fsum(time(key, name) for key in SLOTS if i is None or key[1] == i)

    ratios = [total(baseline, i) / total(method, i) for i in range(8)]
    return dict(by_subject=ratios, median_over_subjects=median(ratios),
                wins=sum(time(k, method) < time(k, baseline) for k in SLOTS),
                paired=stats(pair), total_ratio=total(baseline) / total(method))


for name in METHODS:
    result = summary([by_key[*key, name] for key in SLOTS])
    result["comparison"] = {k: comparison(name, k) for k in KINDS}
    out["methods"][name] = result
compare(read(REPORT), out)
print("Matched complete report", digest(REPORT))
print(f"Matched {len(rows)} receipts, {queries} singleton queries and {batches:,} candidate batches of four")
counts = all_rows["physical"]
assert counts["head_evaluations"] + counts["full_evaluations"] == queries + batches * 4
print("Exact binary64 matches to canonical scores", counts["full_distinct"], "full,",
      counts["head_distinct"], "head")
print("Audit subject | overlap | total inversions | 10+22 crosses | weighted | 16-pair misses | uniform | pass")
for i, (p, _) in enumerate(refs):
    rank = p["metrics"]["ranking"]
    gate = gates[i, "uniform"]
    print(i, p["subject"], rank["overlap"], rank["inversions"], gates[i, "rectangle"]["crossings"],
          gates[i, "weighted"]["statistic"], gates[i, "pairs"]["discordant"], gate["discordant"],
          gate["approve"])
print("Method | head returns | full slots | head slots | folded | pilot | fallback | seconds | wins vs full | full/method")
for name in METHODS:
    m = out["methods"][name]
    n, c = m["physical"], m["comparison"]["full"]
    print(name, m["head_decisions"], n["full_evaluations"], n["head_evaluations"],
          n["folded"], n["pilot"], n["fallback"], f'{m["elapsed"]:.9f}',
          c["wins"], f'{c["total_ratio"]:.9f}')
print("Wrong gated approvals", all_rows["wrong_individual"])
print("Audit 00 boundary example at full score cutoff 0.36")
p, scores = refs[0]
unseen = set(IDS) - set(draws["pilots"][p["subject"]]["order"][:32])
assert gates[0, "uniform"]["approve"]
assert {j for j in IDS if scores["full"][j] > 0.36} == set(ranking(scores["full"])[:16])
for j in (9, 14):
    assert j in unseen
    hf = [ranking(scores[k]).index(j) + 1 for k in ("head", "full")]
    assert (hf[0] <= 16) != (hf[1] <= 16)
    print(f'ID {j} head rank {hf[0]} full rank {hf[1]} full cosine {scores["full"][j]:.9f}')
print("Timing components for uniform, in seconds")
u = out["methods"]["uniform"]
for k, v in u["times"].items():
    print(k, f"{v:.9f}")
print("uniform elapsed minus decision and encoding",
      f'{u["elapsed"] - u["decision"] - u["times"]["encode"]:.9f}')
print("uniform verification", f'{u["verification"]:.9f}')
print("direct full verification", f'{out["methods"]["full"]["verification"]:.9f}')
print("All methods, in seconds")
for k in ("decision", "elapsed", "verification"):
    print(k, f"{all_rows[k]:.9f}")
print("setups", len(groups), f'{out["setup_total_s"]:.9f}', "group sizes", *(len(g) for g in groups))
for k in ("checks_s", "tokenizer_s", "load_s"):
    print("within setup", k, f"{fsum(run[k] for run in runs.values()):.9f}")
paid = fsum([all_rows["elapsed"], out["setup_total_s"], all_rows["verification"]])
print("elapsed + represented setup + verification", f"{paid:.9f}")
print("peak KiB", out["peak_kib"])
for r in range(2):
    rs = [row for row in rows if row["rot"] == r]
    print(f'rotation {r} elapsed {summary(rs)["elapsed"]:.9f}',
          f'setups {fsum(s[-1] for s in runs if s[0] == r):.9f}')
print("Paired clocks | n | uniform | full | full minus uniform | uniform faster | percent saved")
same = [key for key in SLOTS if by_key[*key, "uniform"]["setup"] == by_key[*key, "full"]["setup"]]
print("Pairs spanning setups", [key for key in SLOTS if key not in same])
for label, group in [("all", SLOTS), ("same-setup", same),
                    ("approved", [k for k in SLOTS if gates[k[1], "uniform"]["approve"]]),
                    ("fallback", [k for k in SLOTS if not gates[k[1], "uniform"]["approve"]]),
                    ("first", SLOTS[:8]), ("reverse", SLOTS[8:])]:
    x, y = (fsum(time(k, m) for k in group) for m in ("uniform", "full"))
    wins = sum(time(k, "uniform") < time(k, "full") for k in group)
    print(label, len(group), f"{x:.9f} {y:.9f} {y-x:.9f}", wins, f"{100*(1-x/y):.6f}")
print("Full / uniform elapsed by subject", *(f"{v:.6f}" for v in u["comparison"]["full"]["by_subject"]))
print("Full minus uniform by rotation and subject")
for rot in range(2):
    print(rot, *(f"{time(k, 'full') - time(k, 'uniform'):.6f}" for k in SLOTS if k[0] == rot))
