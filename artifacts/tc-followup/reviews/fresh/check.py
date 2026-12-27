"""Independent scalar replay of the saved query-depth test. Standard library only."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
from heapq import nsmallest
from itertools import combinations, combinations_with_replacement, product
import json
from math import fsum, isclose, isfinite, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
S = BASE / "selection"
P = BASE / "plans"
DATA = dict(bool="google/boolq", math="openai/gsm8k", extract="rajpurkar/squad",
            same="nyu-mll/glue")
Q = {"single": [64], "average": [64, 65, 66, 67]}
IDS = range(64)
ROUNDS = ("first", "second")
LABELS = ("full", "policy")


def read(path):
    return json.loads(path.read_bytes())


def match(a, b):
    """Discrete fields must match exactly, including the type of each flag."""
    if type(a) is float:
        assert isclose(a, b, abs_tol=1e-13, rel_tol=1e-12), (a, b)
    elif type(a) is dict:
        assert a.keys() == b.keys()
        for k in a:
            match(a[k], b[k])
    elif type(a) is list:
        for x, y in zip(a, b, strict=True):
            match(x, y)
    else:
        assert type(a) is type(b) and a == b


def inputs():
    old = read(S / "public-files.json")
    other = read(S / "transfer-inputs.json")["files"]
    for tag, folder, files, name in [("70", "checkpoint", old, "public"),
                                      ("160", "larger", other, "transfer")]:
        pins = read(P / (name + ".json"))[f"EleutherAI/pythia-{tag}m-deduped"]["files"]
        for item, (size, digest) in pins.items():
            n, h = files[f"inputs/{folder}/{item}"]
            assert n == size and digest in ("-", h)
    assert old["inputs/checkpoint/tokenizer.json"] == other["inputs/larger/tokenizer.json"]

    meta = read(S / "fresh-inputs.json")
    pins = read(P / "fresh.json")
    panels, files = {}, {}
    print("Preparation seconds", round(meta["elapsed"], 6))
    print("panel    clipped_prefix clipped_response distinct_retained")
    for k, repo in DATA.items():
        for file, pin in pins[repo]["files"].items():
            split = Path(file).name.split("-")[0]
            files[f"inputs/prospective/{k}/{split}.parquet"] = pin
        item = meta["panels"][k]
        rows = item["rows"]
        assert len(rows) == 68 and 1 <= item["distinct"] <= 68
        for split, block in [("train", rows[:64]), ("test" if k == "math" else "validation", rows[64:])]:
            c = item["counts"][split]
            assert c["chosen"] == len(block) and c["invalid"] == c["repeat"] == 0

            def priority(i):
                return sha256(f"tc-final-depth-v1|{k}|{split}|{i}".encode()).digest(), i

            assert [r[0] for r in block] == nsmallest(len(block), range(c["total"]), key=priority)
        for _, x, dx, y, dy in rows:
            assert x == min(x+dx, 48) > 0 and y == min(y+dy, 12) > 0
        a = sum(r[2] > 0 for r in rows)
        b = sum(r[4] > 0 for r in rows)
        panels[k] = dict(sha256=item["sha256"], inputs=a, responses=b,
                         distinct=item["distinct"], excluded=0)
        print(f"{k:8} {a:14} {b:16} {item['distinct']:17}")
    assert len(files) == 8 and files == meta["files"]
    assert len({p["sha256"] for p in panels.values()}) == 4
    return panels


def gram(parts, mask, n=68):
    g = [[0.] * n for _ in range(n)]
    entries = zip(*(parts[k] for k in mask), strict=True)
    for (i, j), terms in zip(combinations_with_replacement(range(n), 2), entries, strict=True):
        g[i][j] = g[j][i] = fsum(terms)
        assert isfinite(g[i][j])
    return g


def rank(scores, ids=IDS):
    return sorted(ids, key=lambda i: (-scores[i], i))


def discord(one, two, ids=IDS):
    def earlier(s, i, j):
        return (s[i], -i) > (s[j], -j)
    return sum(earlier(one, i, j) != earlier(two, i, j) for i, j in combinations(ids, 2))


def keys(g, queries):
    # The norm of the query sum cancels the same averaging factor in the dot.
    norm2 = fsum(g[i][j] for i, j in product(queries, repeat=2))
    assert norm2 > 0 and all(g[i][i] > 0 for i in IDS)
    return [fsum(g[i][j] for j in queries) / sqrt(g[i][i]*norm2) for i in IDS]


def cosine(g, a, b, centered):
    def weights(winners):
        return [4 * (i in winners) - int(centered) for i in IDS]

    def dot(x, y):
        return fsum(x[i]*y[j]*g[i][j] for i, j in product(IDS, repeat=2))

    x, y = weights(a), weights(b)
    xx, yy = dot(x, x), dot(y, y)
    assert min(xx, yy) > 0
    return dot(x, y) / sqrt(xx*yy)


def decision(ref, query, draw, layers):
    parts = ref["grams"]
    rows = Q[query]
    # Each row in the packed 68 by 68 upper triangle begins at (i,i).
    offsets = [i*(135-i)//2+j for i, j in map(sorted, product(rows, repeat=2))]
    energy = [fsum(part[i] for i in offsets)/len(rows)**2 for part in parts]
    assert min(energy) >= 0 and fsum(energy) > 0
    full = list(range(len(parts)))
    blocks = [[3+2*j, 4+2*j] for j in range(layers)]
    masks = [[0]] + [[0, 2] + sum(blocks[-d:], []) for d in range(1, layers)]
    shares = [fsum(energy[i] for i in m) / fsum(energy) for m in masks]
    depth = next(d for d, share in enumerate(shares) if share >= .9)
    assert depth > 0 and shares[depth-1] < .9 <= shares[depth]
    info = dict(energy=energy, layers=layers, selected_depth=depth, cross=0.,
                available_fraction=shares[-1])
    use = dict(full=full, head=[0], suffix=masks[layers//3], chosen=masks[depth],
               attention=[0, blocks[-2][0], blocks[-1][0]])
    assert sorted(draw) == list(IDS)
    scores = {}
    values = {}
    g = gram(parts, full)
    for name, mask in use.items():
        v = scores[name] = keys(g if name == "full" else gram(parts, mask), rows)
        f = scores["full"]
        a, b = rank(v)[:16], rank(f)[:16]
        inv = discord(v, f)
        sample = None if name == "full" else discord(v, f, draw[:32])
        obs = dict(m=inv, tau=1-inv/1008, overlap=len(set(a) & set(b)), perfect=set(a) == set(b),
                   cos=cosine(g, a, b, True), raw=cosine(g, a, b, False))
        values[name] = dict(selected=a, reference=b, target=obs, inversions=sample,
                            pilot=sample is not None and sample <= 48,
                            pre="query" if name == "full" else None,
                            share=fsum(energy[i] for i in mask)/fsum(energy))
    result = dict(info=info, methods=values)
    match(result, ref["requests"][query])
    r = values["chosen"]
    target = r["target"]
    print(f"{query:7} {ref['key']:7} {depth:2} {shares[depth-1]:.6f} {shares[depth]:.6f} "
          f"{r['inversions']:3} {int(r['pilot'])} {target['m']:3} {target['overlap']:2} "
          f"{target['cos']: .6f} {target['raw']: .6f} {values['head']['target']['m']:4}")
    return result, use, scores


def explicit(ref, masks):
    z = ref["audit"]
    ids = [0, 1, 16, 63, 64, 65, 66, 67]
    assert z["ids"] == ids and z["losses"] == [ref["losses"][i] for i in ids]
    out = {}
    for name, mask in masks.items():
        a = gram(ref["grams"], mask)
        b = gram(z["direct"], mask, 8)
        e = {(i,j): abs(a[u][v]-b[i][j])/sqrt(a[u][u]*a[v][v])
             for i, u in enumerate(ids) for j, v in enumerate(ids)}
        out[name] = max(e.values())
        if name != "chosen":
            match(dict(all=out[name], diag=max(e[i,i] for i in range(8))), z["errors"][name])
    print("BoolQ eight-row scaled errors", " ".join(f"{k}={v:.3g}" for k, v in out.items()))
    del out["chosen"]
    return out


def summarize(rows):
    depths = Counter(str(z["info"]["selected_depth"]) for z in rows.values())
    result = dict(n=len(rows), depth=dict(depths))
    for name in rows["bool"]["methods"]:
        items = [r["methods"][name] for r in rows.values()]
        count = sum(x["pilot"] for x in items)
        out = dict(n=len(items), approved=count, pre=len(items) if name == "full" else 0,
                   paid=64*len(items)-32*count)
        for k in ("tau", "overlap", "cos", "raw"):
            a = [x["target"][k] for x in items]
            out[k] = [min(a), fsum(a)/len(a), max(a)]
        for label, metric, cut in [("kendall", "m", 504), ("recall", "overlap", 12),
                                   ("direction", "cos", .8), ("exact", "overlap", 16)]:
            bad = [x for x in items if (x["target"][metric] > cut if label == "kendall"
                                        else x["target"][metric] < cut)]
            out[label] = len(items)-len(bad)
            out["released_miss_"+label] = sum(x["pilot"] for x in bad)
        result[name] = out
    return result


def clock(z, model_scores, plan, names):
    result, masks, scores = model_scores
    proposed = z["label"] == "policy"
    info = result["info"]
    chosen = result["methods"]["chosen"]
    ids = plan[:32] if proposed else []
    allow = proposed and chosen["pilot"]
    depth = info["selected_depth"] if proposed else info["layers"]
    assert z["method"] == z["label"] and z["depth"] == depth
    assert z["selected"] == ([names[i] for i in masks["chosen"]] if proposed else [])
    assert z["sample"] == ids and z["pilot"] is allow
    assert z["discord"] == (chosen["inversions"] if proposed else None)
    assert 0 <= z["draw"] < z["setup"] < z["cost"] and (z["draw"] > 0) == proposed
    match(info["energy"], z["energy"])
    errors = []
    observed = {}
    for group, method, subset in [("full", "full", ids if allow else IDS),
                                  ("proxy", "chosen", IDS if allow else ids)]:
        actual = observed[group] = {int(i): s for i, s in z[group].items()}
        assert len(actual) == len(z[group]) and set(actual) == set(subset)
        assert rank(actual, subset) == rank(scores[method], subset)
        errors.extend(abs(s - scores[method][i]) for i, s in actual.items())
    if ids:
        assert discord(observed["full"], observed["proxy"], ids) == z["discord"]
        assert (z["discord"] <= 48) == allow
    assert z["order"] == rank(observed["proxy" if allow else "full"])
    assert z["order"] == rank(scores["chosen" if allow else "full"])
    assert max(errors) < 1e-12
    return dict(seconds=z["cost"], full=len(observed["full"]), scores=len(errors), chosen=depth,
                draw=z["draw"], setup=z["setup"], released=allow, max_error=max(errors))


def totals(times, rotation):
    pairs = [t for t in times if rotation in ("all", t["rotation"])]
    group = {label: {k: sum(t[label][k] for t in pairs) for k in
                     ("seconds", "setup", "draw", "scores", "full")} for label in LABELS}
    a, b = [group[label]["seconds"] for label in LABELS]
    print(f"{rotation:7} full={a:.6f} policy={b:.6f} reduction={100*(a-b)/a:.6f}% "
          f"faster={sum(t['faster'] for t in pairs)}/{len(pairs)}")
    if rotation == "all":
        for k, v in group.items():
            print(f"{k:7} full_rows={v['full']:.0f} keys={v['scores']:.0f} "
                  f"setup={v['setup']:.6f} draw={v['draw']:.6f}")
    return dict(n=len(pairs), faster=sum(t["faster"] for t in pairs),
                approved=sum(t["policy"]["released"] for t in pairs),
                max_error=max(t[label]["max_error"] for t in pairs for label in LABELS), **group)


def replay(tag, layers, panels, draws, code):
    summary = read(S / "results" / f"fresh-{tag}.json")
    assert panels == summary["panels"]
    names = ["head", "embedding", "final"] + [
        f"{part}{j}" for j in range(layers) for part in ("attn", "mlp")]
    seen = {}
    times = []
    acquisition = Counter()
    outcomes = {q: {} for q in Q}
    gaps = []

    def receipt(k, action, label):
        p = S / "fresh" / f"{tag}-{k}-{action}-{label}.json.gz"
        raw = p.read_bytes()
        seen[p.name] = sha256(raw).hexdigest()
        z = json.loads(decompress(raw))
        assert (z["key"], z["model"], z["action"], z["label"]) == (k, tag, action, label)
        assert z["code"] == code
        return z

    print(f"\nPythia {tag}M")
    print("query   panel    d    prior    share inv R   m  h  centered       raw head_m")
    for j, k in enumerate(DATA):
        ref = receipt(k, "reference", "reference")
        assert ref["groups"] == names and ref["ids"] == list(range(68))
        assert len(ref["grams"]) == len(names) and len(ref["losses"]) == 68
        assert all(isfinite(v) and v >= 0 for v in ref["losses"])
        a = ref["seconds"]
        assert a["grams"] > a["read_grams"] + a["write_factors"] > 0 and a["audit"] >= 0
        acquisition.update(a)
        for q in Q:
            trial = decision(ref, q, draws[k][q], layers)
            outcomes[q][k] = trial[0]
            match(trial[0], summary["rows"][q][k])
            if q == "single":
                first = trial
                for route in ("full", "chosen"):
                    s = sorted(trial[2][route])
                    gaps.extend(y-x for x, y in zip(s, s[1:]))
        if k == "bool":
            match({k: explicit(ref, first[1])}, summary["explicit"])
        else:
            assert ref["audit"] is None

        prior = {}
        for r, rotation in enumerate(ROUNDS):
            saved = summary["timings"][len(times)]
            expected = list(LABELS)[::(-1 if (j+r)%2 else 1)]
            pair = dict(key=k, rotation=rotation, order=expected)
            for label in LABELS:
                z = receipt(k, rotation, label)
                stable = {field: z[field] for field in
                          ("energy", "sample", "discord", "order", "full", "proxy", "pilot")}
                if r:
                    assert stable == prior[label]
                prior[label] = stable
                pair[label] = clock(z, first, draws[k]["single"], names)
            assert prior["full"]["energy"] == prior["policy"]["energy"]
            assert prior["policy"]["full"].items() <= prior["full"]["full"].items()
            pair["faster"] = pair["policy"]["seconds"] < pair["full"]["seconds"]
            match(pair, saved)
            times.append(pair)

    assert seen == summary["inputs"] and len(times) == len(summary["timings"])
    match(dict(acquisition), summary["reference"])
    print(f"Reference seconds grams={acquisition['grams']:.6f} audit={acquisition['audit']:.6f}")
    for q, rows in outcomes.items():
        stats = summarize(rows)
        match(stats, summary["summary"][q])
        v = stats["chosen"]
        print(f"{q:7} release={v['approved']}/4 Kendall={v['kendall']}/4 "
              f"rank_misses={v['released_miss_kendall']} set_changes={v['released_miss_exact']} "
              f"head_pass={stats['head']['approved']}/4 head_Kendall={stats['head']['kendall']}/4")
    print("panel    round   planned_first full_s    policy_s   reduction")
    for t in times:
        a, b = [t[label]["seconds"] for label in LABELS]
        print(f"{t['key']:8} {t['rotation']:7} {t['order'][0]:13} {a:9.6f} {b:9.6f} "
              f"{100*(a-b)/a:10.6f}%")
    clocks = {r: totals(times, r) for r in (*ROUNDS, "all")}
    match(clocks, summary["clocks"])
    error = clocks["all"]["max_error"]
    assert min(gaps) > 2*error
    print(f"Max key difference {error:.3g}, min full or chosen first-query gap {min(gaps):.3g}")
    return set(seen)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    manifest = (HERE / "inputs.sha256").read_text().splitlines()
    hashes = {}
    for line in manifest:
        digest, name = line.split("  ")
        path = HERE.parents[3] / name
        assert sha256(path.read_bytes()).hexdigest() == digest, name
        hashes[path.name] = digest
    files = ("collect.py contrasts.py energy_policy.py evaluate.py features.py fresh.py "
             "fresh-draws.json fresh-inputs.json fresh.json fresh_prepare.py get_extra.py "
             "night_guard.py one_cpu.sh policy.py prepare.py timed.py transfer.py "
             "transfer-draws.json transfer-inputs.json transfer.json transfer_clock.py "
             "transfer_inputs.py transfer_policy.py")
    code = {key: hashes[key] for key in files.split()}
    draws = read(P / "fresh-draws.json")
    assert set(draws) == set(DATA) and all(set(z) == set(Q) for z in draws.values())
    assert len({tuple(v) for z in draws.values() for v in z.values()}) == 8
    panels = inputs()
    seen = set()
    for tag, layers in [("70", 6), ("160", 12)]:
        seen |= replay(tag, layers, panels, draws, code)
    assert len(seen) == 40 and seen == {p.name for p in (S / "fresh").glob("*.json.gz")}
    print(f"\nPassed {len(manifest)} input hashes, {len(seen)} receipts and both summaries.")


if __name__ == "__main__":
    main()
