"""Independent scalar replay of the transfer summaries. Uses only the standard library."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import comb, fsum, isclose, sqrt
from pathlib import Path
import gzip
import json

ROOT = Path(__file__).resolve().parents[2]
S, P = ROOT / "selection", ROOT / "plans"
KINDS = ("common", "quartz", "wiki", "program")
PANELS = [f"{kind}{n}" for n in range(4) for kind in KINDS]
IDS = range(64)
CUTS = {"head": 25, "attention": 40, "suffix": 25}
RULES = {"full": {}, "pilot": {"attention": 48}, "adaptive": CUTS}


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def prerequisites():
    draws = read(P / "transfer-draws.json")
    assert set(draws) == {f"{k}-{q}" for k in PANELS + ["dev0"] for q in ("single", "average")}
    for d in draws.values():
        assert d["coin"] in range(40)
        assert all(sorted(d[k]) == list(IDS) for k in ("kendall", "recall", "exact", "thinned"))
    meta = read(S / "transfer-inputs.json")
    assert meta["script"] == digest(S / "transfer_inputs.py") and set(meta["panels"]) == set(PANELS)
    pinned = {}
    for repo, spec in read(P / "transfer.json").items():
        folder = "larger" if repo.startswith("EleutherAI/") else repo.split("/")[-1]
        pinned.update({f"inputs/{folder}/{k}": v for k, v in spec["files"].items()})
    assert meta["files"] == pinned
    prior = read(S / "public-files.json")
    assert prior["inputs/checkpoint/tokenizer.json"] == pinned["inputs/larger/tokenizer.json"]
    assert prior["inputs/checkpoint/model.safetensors"] == read(P / "public.json")[
        "EleutherAI/pythia-70m-deduped"]["files"]["model.safetensors"]
    for kind in KINDS:
        panels = [meta["panels"][kind + str(j)]["rows"] for j in range(4)]
        assert all(len(panel) == 68 for panel in panels)
        for split, part in (("train", slice(64)), ("validation", slice(64, 68))):
            rows = [r for panel in panels for r in panel[part]]
            pool = meta["pools"][kind + "-" + split]
            assert all(0 < r["prefix"] <= 48 and 0 < r["response"] <= 12 for r in rows)
            indices = [r["index"] for r in rows]
            assert len(set(indices)) == len(indices) == pool["chosen"]
            assert all(0 <= i < pool["total"] for i in indices)
            ranks = [sha256(f"sufficient-work-transfer-v1|{kind}|{split}|{i}".encode()).digest()
                     for i in indices]
            assert ranks == sorted(ranks)
    lines = (ROOT / "probes/multi_hinge.txt").read_text().splitlines()
    hinges = {int(r): int(s) for r, s in (line.split() for line in lines if line[0].isdigit())}
    bound = sum(Fraction(hinges[r], comb(64, 32) * (r - t))
                for r, t in zip((31, 60, 31), CUTS.values(), strict=True))
    pilot = Fraction(hinges[61], comb(64, 32) * (61 - 48))
    assert max(bound, pilot) < Fraction(1, 20)
    print("per-request bounds from stored hinges", "adaptive", bound, "pilot", pilot)
    return draws, bound


def gram(rows, n):
    g = [[0.0] * n for _ in range(n)]
    for (i, j), col in zip(combinations_with_replacement(range(n), 2), zip(*rows, strict=True),
                           strict=True):
        g[i][j] = g[j][i] = fsum(col)
    return g


def scores(g, count, n=64):
    q = range(n, n + count)
    sq = fsum(g[i][j] for i in q for j in q)
    return {i: fsum(g[i][j] for j in q) / sqrt(g[i][i] * sq) for i in range(n)}


def rank(keys, ids):
    return sorted(ids, key=lambda i: (-keys[i], i))


def discordance(a, b, ids):
    return sum(((-a[i], i) < (-a[j], j)) != ((-b[i], i) < (-b[j], j))
               for i, j in combinations(ids, 2))


def decide(values, sample, rule):
    seen = {}
    for k, t in RULES[rule].items():
        seen[k] = discordance(values["full"], values[k], sample)
        if seen[k] <= t:
            return k, seen
    return "full", seen


def bilinear(g, a, b):
    return fsum(u * v * g[i][j] for i, u in enumerate(a) for j, v in enumerate(b))


def updates(g, x, y, offset):
    a, b = [[int(i in top) - offset for i in IDS] for top in (x, y)]
    return bilinear(g, a, b) / sqrt(bilinear(g, a, a) * bilinear(g, b, b))


def compare(values, mats, name, row, d):
    h, f = values[name], values["full"]
    a, b = rank(h, IDS), rank(f, IDS)
    assert row["order"] == a and row["ties"] == 0
    x, y = set(a[:16]), set(b[:16])
    m, overlap = discordance(h, f, IDS), len(x & y)
    cos = updates(mats["full"], x, y, .25)
    targets = dict(m=m, tau=1-m/1008, overlap=overlap, perfect=x == y, cos=cos,
                   raw=updates(mats["full"], x, y, 0))
    for k, v in targets.items():
        assert isclose(v, row["targets"][k], rel_tol=1e-12, abs_tol=1e-13)
    w = [int(i in x) - .25 for i in IDS]
    visible = bilinear(mats[name], w, w)
    assert visible > 0 and isclose(visible, row["visible_sq"], rel_tol=1e-12)
    outcomes = {"kendall": m <= 504, "recall": overlap >= 12, "exact": x == y,
                "direction": cos >= .8, "thinned": cos >= .8}
    for gate, good in outcomes.items():
        saved = row["decision"][gate]
        if gate == "kendall":
            sample = d["kendall"][:32]
            passed = discordance(h, f, sample) <= 48
        else:
            s, t = {"recall": (9, 22), "thinned": (16, 16)}.get(gate, (16, 46))
            order = d["exact" if gate == "direction" else gate]
            ins = [i for i in order if i in x][:s]
            outs = [i for i in order if i not in x][:t]
            sample = ins + outs
            passed = max(map(b.index, ins)) < min(map(b.index, outs))
            # Condition on the first sampled outsider in full order.
            count = sum(comb(b.index(i)-j, s) * comb(47-j, t-1)
                        for j, i in enumerate(i for i in b if i not in x))
            prob = Fraction(count, comb(16, s) * comb(48, t))
            if gate == "thinned":
                passed = passed and d["coin"] < 3
                prob *= Fraction(3, 40)
            assert prob == Fraction(saved["probability"]) and (good or prob <= Fraction(1, 20))
        assert saved["sample"] == sample and saved["approved"] == passed
        assert saved["good"] == good and saved["wrong"] == (passed and not good)
        assert saved["full"] == (len(sample) if passed else 64)
    return m


def check_clocks(model, key, code, values, sample, saved):
    totals = []
    shared = {}
    expected_code = dict(code, **{f: digest(S / f) for f in ("transfer_clock.py", "timed.py")})
    for rotation in (1, 2):
        for rule, cuts in RULES.items():
            path = S / "transfer-clock" / f"{model}-{rotation}-{key}-{rule}.json"
            z = read(path)
            assert z["code"] == expected_code
            assert (z["model"], z["key"], z["rotation"], z["policy"]) == (model, key, rotation, rule)
            assert z["draw_s"] >= 0 and (z["draw_s"] > 0) == bool(cuts)
            assert 0 < z["query_s"] < z["seconds"] - z["draw_s"]
            assert z["sample"] == (sample if cuts else [])
            selected, counts = decide(values, sample, rule)
            timed = {k: {int(i): v for i, v in row.items()} for k, row in z["scores"].items()}
            assert set(timed) == {"full", *cuts}
            assert (selected, counts) == (z["method"], z["pairs"]) == decide(timed, sample, rule)
            assert rank(values[selected], IDS) == z["result"] == rank(timed[selected], IDS)
            errors = []
            for k, row in timed.items():
                assert set(row) == set(IDS if k == selected else sample)
                assert rank(row, row) == rank(values[k], row) and len(set(row.values())) == len(row)
                for i, v in row.items():
                    assert shared.setdefault((k, i), v) == v
                    errors.append(abs(v - values[k][i]))
            assert max(errors) < 1e-12
            receipt = saved[rotation, key, rule]
            assert receipt["sha256"] == digest(path) and receipt["selected"] == selected
            assert (receipt["n"], receipt["seconds"], receipt["draws"], receipt["query"]) == (
                len(errors), z["seconds"], z["draw_s"], z["query_s"])
            totals.append((rotation, key, rule, selected, z["seconds"], max(errors)))
    return totals


def clocks(totals, expected):
    assert len(totals) == 48
    full = {(r, k): t for r, k, p, _, t, _ in totals if p == "full"}
    print("clock max absolute key error", max(z[-1] for z in totals))
    for rule in RULES:
        runs = [(r, k, m, t, full[r, k]) for r, k, p, m, t, _ in totals if p == rule]
        for rotation in ("1", "2", "all"):
            saved = expected[rotation][rule]
            rows = [z for z in runs if rotation in ("all", str(z[0]))]
            seconds = fsum(z[3] for z in rows)
            faster = sum(t < base for _, _, _, t, base in rows)
            assert isclose(seconds, saved["seconds"], rel_tol=1e-14)
            assert Counter(z[2] for z in rows) == saved["depths"]
            assert (len(rows), faster) == (saved["n"], saved["faster"])
            print(rule, rotation, len(rows), f"{seconds:.6f}s", "faster", faster, saved["depths"])
        if rule == "adaptive":
            for state in ("release", "fallback"):
                rows = [z for z in runs if (z[2] == "full") == (state == "fallback")]
                print(state, len(rows), "adaptive/full", *(f"{fsum(z[i] for z in rows):.6f}"
                      for i in (3, 4)), "faster", sum(t < base for _, _, _, t, base in rows))


def check(model, depth, draws, bound):
    results = read(S / "results" / f"transfer-{model}.json")
    saved = {(z["rotation"], z["key"], z["policy"]): z for z in results["times"]}
    assert len(saved) == len(results["times"]) == 48 and Fraction(results["risk"]) == bound
    assert set(results["inputs"]) == set(PANELS + ["dev0"])
    totals, errors, gaps = [], [], []
    requests = {"single": [], "average": []}
    print("model", model)
    for key in [*PANELS, "dev0"]:
        path = S / "transfer" / f"{model}-{key}.json.gz"
        assert digest(path) == results["inputs"][key]
        rec = json.loads(gzip.decompress(path.read_bytes()))
        assert rec["key"] == key and rec["model"] == model and rec["ids"] == list(range(68))
        groups = rec["groups"]
        assert groups == ["head", "embedding", "final"] + [
            f"{kind}{j}" for j in range(depth) for kind in ("attn", "mlp")]
        selections = dict(full=groups, head=["head"], attention=["head", f"attn{depth-2}",
                          f"attn{depth-1}"], suffix=["head", "final", *groups[-2*(depth//3):]])
        mats = {k: gram([rec["grams"][groups.index(n)] for n in names], 68)
                for k, names in selections.items()}
        if key.endswith("0"):
            direct = rec["audit"]
            ids = direct["ids"]
            assert ids == [0, 1, 16, 63, 64, 65, 66, 67]
            assert direct["losses"] == [rec["losses"][i] for i in ids]
            for k, names in selections.items():
                u = gram([direct["direct"][groups.index(n)] for n in names], 8)
                a = [[mats[k][i][j] for j in ids] for i in ids]
                e = max(abs(u[i][j] - a[i][j]) / sqrt(a[i][i] * a[j][j])
                        for i, j in combinations_with_replacement(range(8), 2))
                assert abs(e - results["explicit"][key + "-" + k]) < 1e-13
                errors.append(e)
                for n in (1, 4):
                    assert rank(scores(u, n, 4), range(4)) == rank(scores(a, n, 4), range(4))
        for query, n in (("single", 1), ("average", 4)):
            name = key + "-" + query
            d, req = draws[name], rec["requests"][query]
            sample = d["kendall"][:32]
            values = {k: scores(g, n) for k, g in mats.items()}
            assert rank(values["full"], IDS) == req["full_order"] and req["full_ties"] == 0
            for row in values.values():
                seq = sorted(row.values())
                gaps.append(min(b-a for a, b in zip(seq, seq[1:])))
            counts = {k: compare(values, mats, k, req[k], d) for k in CUTS}
            q = range(64, 64 + n)
            energy = {k: fsum(g[i][j] for i in q for j in q) for k, g in mats.items()}
            for plane, share in zip(rec["grams"], req["query_share"], strict=True):
                block = gram([plane], 68)
                assert isclose(share, fsum(block[i][j] for i in q for j in q) / energy["full"],
                               rel_tol=1e-12, abs_tol=1e-15)
            for k in CUTS:
                assert isclose(req[k]["query_share"], energy[k] / energy["full"], rel_tol=1e-12)
            method, seen = decide(values, sample, "adaptive")
            eligible = [k for k, m in counts.items() if m <= 504]
            a = req["adaptive"]
            assert a["eligible"] == eligible and (method, seen) == (a["method"], a["pairs"])
            assert a["approved"] == (method != "full") and a["full"] == (64 if method == "full" else 32)
            assert a["wrong"] == (method != "full" and method not in eligible)
            if key == "dev0":
                continue
            requests[query].append(req)
            assert results["decisions"][name]["adaptive"] == a
            for k in CUTS:
                for gate, outcome in req[k]["decision"].items():
                    if outcome["wrong"]:
                        print("wrong gate", name, k, gate, "overlap", req[k]["targets"]["overlap"],
                              "release probability", outcome.get("probability"))
            if n == 1 and key in PANELS[:8]:
                totals.extend(check_clocks(model, key, rec["code"], values, sample, saved))
                print(key, "pilot inversions", seen, "population inversions", counts, "choice", method)
    assert min(gaps) > 0
    print("minimum key gap", min(gaps), "max direct scaled Gram error", max(errors))
    clocks(totals, results["clocks"])
    for query, data in results["summary"]["all"].items():
        decisions = [row["adaptive"] for row in requests[query]]
        expected = data["adaptive"]
        assert expected["count"] == Counter(d["method"] for d in decisions)
        assert expected["wrong"] == sum(d["wrong"] for d in decisions) == 0
        assert expected["any_good"] == sum(bool(d["eligible"]) for d in decisions)
        assert expected["full"] == sum(d["full"] for d in decisions)
        assert expected["good_available_fallback"] == sum(
            bool(d["eligible"]) and not d["approved"] for d in decisions)
        assert expected["none_good_fallback"] == sum(
            not d["eligible"] and not d["approved"] for d in decisions)
        print(query, "adaptive", expected)
        for k in CUTS:
            assert isclose(data[k]["query_share"][1], fsum(
                row[k]["query_share"] for row in requests[query]) / 16, rel_tol=1e-12)
            for test in ("kendall", "recall", "direction", "exact", "thinned"):
                for field in ("good", "approved", "wrong", "full"):
                    assert data[k][test][field] == sum(
                        row[k]["decision"][test][field] for row in requests[query])
            print(k, "mean query share", round(data[k]["query_share"][1], 6),
                  "good/released/wrong for Kendall, recall, direction, exact",
                  *[tuple(data[k][test][field] for field in ("good", "approved", "wrong"))
                    for test in ("kendall", "recall", "direction", "exact")])


if __name__ == "__main__":
    assert __debug__
    inputs = prerequisites()
    check("70", 6, *inputs)
    check("160", 12, *inputs)
