"""Replay stored Pythia clocks and all-pairs decisions without loading a model."""

from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import comb, fsum, isclose, isfinite, sqrt
from pathlib import Path


ROOT = Path("artifacts/tc-followup")
SELECTION = ROOT / "selection"
IDS = range(64)
WIDTH = 68
CORPORA = ("easy", "challenge", "openbook", "hellaswag")
LOSSES = ("letter", "text")
GROUPS = ("head", "embedding", "final") + tuple(
    f"{branch}{layer}" for layer in range(6) for branch in ("attn", "mlp")
)
INDEX = tuple(
    tuple(min(i, j) * (2 * WIDTH - min(i, j) + 1) // 2 + abs(i - j) for j in range(WIDTH))
    for i in range(WIDTH)
)
SPLITS = {"recall": (9, 22), "direction": (16, 46)}


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def digests(names):
    return {name: sha256(((ROOT / "plans" if name == "draws.json" else SELECTION)
                          / name).read_bytes()).hexdigest() for name in names}


def tasks(indices):
    return [(f"{corpus}{i}", loss) for i in indices for corpus in CORPORA for loss in LOSSES]


def keys(gram, query):
    query_rows = range(64, 65 if query == "single" else 68)
    q2 = fsum(gram[INDEX[i][j]] for i in query_rows for j in query_rows)
    return tuple(fsum(gram[INDEX[i][j]] for j in query_rows) /
                 sqrt(gram[INDEX[i][i]] * q2) for i in IDS)


def rank(scores, ids=IDS):
    return sorted(ids, key=lambda i: (-scores[i], i))


def discordance(order, reference):
    positions = {i: k for k, i in enumerate(reference)}
    return sum(positions[i] > positions[j] for i, j in combinations(order, 2))


def weights(order):
    winners = set(order[:16])
    return [3 if i in winners else -1 for i in IDS]


def product(gram, left, right):
    return fsum(gram[INDEX[i][j]] * left[i] * right[j] for i in IDS for j in IDS)


def policy(method, proxy, full, draw, visible):
    if method == "kendall":
        sample = draw["kendall"][:32]
        selected = set(sample)
        count = discordance([i for i in proxy if i in selected], [i for i in full if i in selected])
        return sample, count <= 48, count
    n, m = SPLITS[method]
    insiders = set(proxy[:16])
    priority = draw["exact" if method == "direction" else method]
    inside = [i for i in priority if i in insiders][:n]
    outside = [i for i in priority if i not in insiders][:m]
    positions = {i: k for k, i in enumerate(full)}
    clean = max(positions[i] for i in inside) < min(positions[i] for i in outside)
    return inside + outside, clean and (method != "direction" or visible), None


def observe(full_gram, proxy_gram, query, draw):
    proxy_keys, full_keys = keys(proxy_gram, query), keys(full_gram, query)
    proxy, full = rank(proxy_keys), rank(full_keys)
    a, b = weights(proxy), weights(full)
    visible = product(proxy_gram, a, a)
    a2, b2 = product(full_gram, a, a), product(full_gram, b, b)
    cosine = max(-1, min(1, product(full_gram, a, b) / sqrt(a2 * b2)))
    return {"head": proxy_keys, "full": full_keys, "orders": {"head": proxy, "full": full},
            "m": discordance(proxy, full), "cos": cosine,
            "overlap": len(set(proxy[:16]) & set(full[:16])), "visible_sq": visible / 16,
            "gates": {m: policy(m, proxy, full, draw, visible > 0)
                      for m in ("kendall", "recall", "direction")}}


def quality_counts(label, rows):
    ns = Counter()
    for ob in rows:
        good = {"kendall": ob["m"] <= 504, "recall": ob["overlap"] >= 12,
                "direction": ob["cos"] >= .8}
        for method, valid in good.items():
            sample, passed, _ = ob["gates"][method]
            ns[method, "good"] += valid
            ns[method, "passed"] += passed
            ns[method, "wrong"] += passed and not valid
            ns[method, "full"] += len(sample) if passed else 64
        ns["exact", "good"] += ob["overlap"] == 16
    counts = {m: tuple(ns[m, k] for k in ("good", "passed", "wrong", "full"))
              for m in ("kendall", "recall", "direction")}
    inversions = [ob["gates"]["kendall"][2] for ob in rows]
    print(label, len(rows), counts, "exact", ns["exact", "good"],
          "pilot inversions", (min(inversions), max(inversions)),
          "min tau", round(1 - max(ob["m"] for ob in rows) / 1008, 8),
          "min direction cosine", round(min(ob["cos"] for ob in rows), 8))


def replay_grams(draws, attention):
    primary = read(SELECTION / "results/requests.json")
    attention_ref = read(SELECTION / "results/attention.json.gz")["requests"]
    code = digests(("collect.py", "features.py", "prepare.py"))
    pool = {}
    for key, loss in [("dev0", loss) for loss in LOSSES] + tasks(range(8)):
        g = read(SELECTION / "grams" / f"{key}-{loss}.json.gz")
        assert (g["key"], g["loss"], g["stop"], g["ids"]) == (key, loss, None, list(range(WIDTH)))
        assert tuple(g["groups"]) == GROUPS and g["code"] == code and len(g["losses"]) == WIDTH
        full = tuple(map(fsum, zip(*g["grams"], strict=True)))
        proxies = [g["grams"][GROUPS.index(name)] for name in ("head", "attn4", "attn5")]
        proxy = tuple(map(fsum, zip(*proxies, strict=True))) if attention else proxies[0]
        if attention and key != "dev0" and int(key[-1]) < 2:
            continue
        for query in ("single", "average") if key != "dev0" else ("single",):
            name = f"{key}-{loss}-{query}"
            draw = draws[name]
            assert all(sorted(draw[m]) == list(IDS) for m in ("kendall", "recall", "exact", "thinned"))
            ob = pool[name] = observe(full, proxy, query, draw)
            if key == "dev0":
                continue
            ref = attention_ref[name]["attention45"] if attention else primary[name]
            assert ob["orders"]["full"] == primary[name]["full_order"], name
            assert ob["orders"]["head"] == ref["proxy_order" if attention else "head_order"], name
            assert all(ob[k] == ref["targets"][k] for k in ("m", "overlap")), name
            assert isclose(ob["cos"], ref["targets"]["cos"], abs_tol=1e-12), name
            assert isclose(ob["visible_sq"], ref["visible_sq"], abs_tol=1e-12), name
            for method, (sample, passed, _) in ob["gates"].items():
                assert (sample, passed) == (ref["decision"][method]["sample"],
                                            ref["decision"][method]["approved"]), (name, method)
    for query in ("single", "average"):
        quality_counts(query, [ob for n, ob in pool.items() if n.endswith(query) and not n.startswith("dev")])
    return pool


def verify_measurement(m, method, ob):
    assert m["policy"] == method and 0 <= m["query_s"] + m["draw_s"] <= m["seconds"]
    direct = method in ("head", "full")
    probe, approved = ([], None) if direct else ob["gates"][method][:2]
    assert m["probe"] == probe and m["approved"] is approved
    if method == "direction":
        assert m["visible"] is (ob["visible_sq"] > 0)
    result = method if direct else ("head" if approved else "full")
    assert m["result"] == ob["orders"][result]
    expected = {"head": set(IDS), "full": set(IDS)}
    if direct:
        expected["head" if method == "full" else "full"] = set()
        assert m["draw_s"] == 0.0
    elif approved:
        expected["full"] = set(probe)
    elif method == "kendall":
        expected["head"] = set(probe)
    error = 0.0
    for field, ids in expected.items():
        measured = {int(i): value for i, value in m[field].items()}
        assert measured.keys() == ids and all(isfinite(v) for v in measured.values())
        assert rank(measured, ids) == [i for i in ob["orders"][field] if i in ids]
        error = max(error, max((abs(v - ob[field][i]) for i, v in measured.items()), default=0.0))
    assert error < 1e-8
    return error


def replay_clocks(pool, attention):
    folder, table = ("attention-clock", "proxy-clocks") if attention else ("timings", "clocks")
    summary = read(SELECTION / "results" / f"{table}.json")
    assert summary["max_abs_key_diff"] == max(r["max_abs_key_diff"] for r in summary["rows"])
    archived = {(r["rotation"], r["name"], r["policy"]): r for r in summary["rows"]}
    methods = ["full", "head", "kendall"] + ([] if attention else ["recall", "direction"])
    code = digests(["timed.py", "features.py", "policy.py", "draws.json"] +
                   (["timed_attention.py"] if attention else []))
    final = tasks(range(2, 4) if attention else range(2))
    measurements, diff = {}, 0.0
    for rot in range(3):
        for index, (key, loss) in enumerate(final if rot else [("dev0", l) for l in LOSSES]):
            name = f"{key}-{loss}-single"
            shift = index % len(methods)
            order = methods[shift:] + methods[:shift]
            if rot == 2:
                order.reverse()
            box = {}
            for method in order:
                path = SELECTION / folder / f"{rot}-{index:02d}-{method}.json"
                rec = read(path)
                assert (rec["code"], rec["name"], rec["order"], rec["rotation"]) == (code, name, order, rot)
                m = measurements[rot, name, method] = box[method] = rec["measurement"]
                error = verify_measurement(m, method, pool[name])
                diff = max(diff, error)
                row = archived.pop((rot, name, method))
                assert row["sha256"] == sha256(path.read_bytes()).hexdigest()
                assert all(row[k] == m[k] for k in ("seconds", "draw_s", "approved", "peak_kib"))
                assert isclose(error, row["max_abs_key_diff"], rel_tol=0, abs_tol=1e-15)
            for method in methods[2:]:
                for metric in ("head", "full"):
                    assert all(box[metric][metric][i] == v for i, v in box[method][metric].items())
    assert not archived
    for (rot, name, method), m in measurements.items():
        if rot == 1:
            other = measurements[2, name, method]
            assert all(m[k] == other[k] for k in ("head", "full", "result", "approved", "probe"))
    print(len(measurements), "clock receipts matched with largest absolute key difference", format(diff, ".4g"))
    names = [f"{key}-{loss}-single" for key, loss in final]
    quality_counts("timed single", [pool[n] for n in names])
    for key, values in summary["totals"].items():
        loss, rot = key.split("-")
        requests = [(r, n) for r in (1, 2) for n in names
                    if (rot == "both" or int(rot) == r) and (loss == "both" or f"-{loss}-" in n)]
        assert values["n"] == len(requests)
        for method in methods:
            actual = [measurements[r, n, method]["seconds"] for r, n in requests]
            base = [measurements[r, n, "full"]["seconds"] for r, n in requests]
            faster = sum(t < b for t, b in zip(actual, base, strict=True))
            assert isclose(fsum(actual), values["seconds"][method], rel_tol=0, abs_tol=1e-10)
            assert faster == values["faster"][method]
            print(key, method, fsum(actual), "full/route", round(fsum(base) / fsum(actual), 8),
                  "faster", faster, "of", len(requests))
    for method in methods[1:]:
        deltas = {(r, n): measurements[r, n, method]["seconds"] - measurements[r, n, "full"]["seconds"]
                  for r in (1, 2) for n in names}
        flips = [n for n in names if deltas[1, n] * deltas[2, n] < 0]
        slowest = max(deltas, key=deltas.get)
        print(method, "sign changes", len(flips), flips, "max route minus full", slowest, deltas[slowest])
    if not attention:
        print("Direction visible in timed pairs", sum(measurements[r, n, "direction"]["visible"]
                                                    for r in (1, 2) for n in names))
    examples = ("challenge2-text-single", "openbook7-text-average") if attention else ("easy2-letter-single",)
    for name in examples:
        ob = pool[name]
        proxy, full = (set(ob["orders"][m][:16]) for m in ("head", "full"))
        print(name, "Kendall pilot", ob["gates"]["kendall"][1:], "full discordances", ob["m"],
              "proxy-only", sorted(proxy - full), "full-only", sorted(full - proxy),
              "centered cosine", ob["cos"])


def main():
    draws = read(ROOT / "plans/draws.json")
    for attention in (False, True):
        print("Attention" if attention else "Readout")
        replay_clocks(replay_grams(draws, attention), attention)
    a = Fraction(comb(11, 9), comb(16, 9))
    b = Fraction(comb(43, 22), comb(48, 22))
    print("Clean gate bad-panel bounds", a + b - a * b, Fraction(2, 48))


if __name__ == "__main__":
    assert __debug__
    main()
