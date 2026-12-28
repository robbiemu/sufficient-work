"""Internal cross-check of the four key reports and three paired Gram samples."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import isclose, sqrt
from pathlib import Path
from statistics import fmean, median
import gzip
import json

import key_report

X = Path(__file__).resolve().parents[2]
S = X / "selection"
R = S / "results"
IDS = range(64)
PAIRS = list(combinations_with_replacement(range(68), 2))
METHODS = "head attention keys earlier last keys_only one two first_one full".split()
SAMPLES = ("openbook0-letter", "70-common2", "160-common2")


def read(path):
    return json.loads(path.read_bytes())


def close(a, b):
    assert isclose(a, b, rel_tol=2e-11, abs_tol=2e-13), (a, b)


def names(cohort):
    if cohort.startswith("old"):
        return {f"{kind}{j}-{loss}" for j in ([0] if cohort == "old-training" else [2, 3])
                for kind in ("challenge", "easy", "openbook", "hellaswag")
                for loss in ("letter", "text")}
    tag = cohort.split("-")[1]
    return {f"{tag}-{kind}{j}" for kind in ("common", "quartz", "wiki", "program")
            for j in range(4)}


def summary(cohort, data, q):
    rows, report = data["answers"], data["summary"][q]
    old = cohort.startswith("old")
    assert set(rows) == names(cohort) and report["n"] == len(rows)
    ref = read(R / "requests.json") if old else read(R / f"{cohort}.json")["decisions"]
    requests = {name: row["queries"][q] for name, row in rows.items()}
    table = {k: [u["methods"][k] for u in requests.values()] for k in METHODS}
    for name, u in requests.items():
        tokens = {"wiki0": 43, "wiki1": 42, "wiki2": 41, "wiki3": 37}
        assert all(l["first_tokens"] == tokens.get(rows[name]["key"], 1)
                   for l in rows[name]["inputs"])
        m = u["methods"]
        assert set(m) == set(METHODS)
        for tag, key in (("keys", "key"), ("one", "one"), ("two", "two"),
                         ("first_one", "front")):
            z = "first_rank_front_share" if key == "front" else f"query_{key}_share"
            close(m[tag]["query_fraction"], m["head"]["query_fraction"] + u[z])
        close(u["query_key_share"], m["keys_only"]["query_fraction"])
        close(u["first_key_fraction"], u["query_one_share"] / u["query_key_share"])
        if old:
            v = ref[f"{name}-{q}"]
            assert v["targets"] == m["head"]["result"]
            assert v["full_order"][:16] == m["full"]["selected"]
        else:
            v = ref[f"{rows[name]['key']}-{q}"]
            for k in ("head", "attention"):
                assert v[k]["pilot"] == m[k]["approved"]
                for field, value in v[k]["targets"].items():
                    actual = m[k]["result"][field]
                    if field in ("cos", "raw"):
                        assert abs(actual - value) < 3.34e-16 and (actual >= .8) == (value >= .8)
                    else:
                        assert actual == value
                close(v[k]["energy"], m[k]["query_fraction"])
    counts = []
    for k, entries in table.items():
        r = report[k]
        assert r["valid"] == len(rows) and r["ties"] == r["weak_cut"] == 0
        t = [e["result"] for e in entries]
        for e, full in zip(entries, table["full"], strict=True):
            z = e["result"]
            assert not e["undefined"] and e["ties"] == 0 and e["gap"] > 1e-8
            assert e["approved"] == (k != "full" and e["sample"] <= 48)
            assert z["overlap"] == len(set(e["selected"]) & set(full["selected"]))
            assert z["perfect"] == (z["overlap"] == 16)
            close(z["tau"], 1 - z["m"]/1008)
        for field in ("cos", "raw", "tau", "overlap"):
            seq = [v[field] for v in t]
            for a, b in zip(r[field], [min(seq), fmean(seq), max(seq)], strict=True):
                close(a, b)
        good = dict(kendall=[v["m"] <= 504 for v in t], direction=[v["cos"] >= .8 for v in t],
                    recall=[v["overlap"] >= 12 for v in t], exact=[v["perfect"] for v in t])
        for rule, flags in good.items():
            assert sum(flags) == r[rule]
            assert sum(e["approved"] and not b for e, b in zip(entries, flags)) == r["miss_"+rule]
        assert r["approved"] == sum(e["approved"] for e in entries)
        counts.append(k + "=" + "/".join(str(r[f]) for f in (*good, "approved")))
    diff = sum(set(a["selected"]) != set(b["selected"])
               for a, b in zip(table["keys"], table["attention"]))
    assert all(a["approved"] == b["approved"] for a, b in zip(table["keys"], table["attention"]))
    print(cohort, q, len(rows), *counts)
    z = report["keys"]
    print(f"  keys query {fmean(u['query_key_share'] for u in requests.values()):.6f}",
          f"with readout {fmean(e['query_fraction'] for e in table['keys']):.6f}",
          f"cos {z['cos'][1]:.6f} raw {z['raw'][1]:.6f} sets differing from attention {diff}",
          "Kendall errors on pass", z["miss_kendall"], "inexact on pass", z["miss_exact"])


def layers(data):
    for j in range(2):
        ls = [r["inputs"][j] for r in data["answers"].values()]
        for layer in ls:
            close(sum(h["amount"] for h in layer["heads"]), layer["amount"])
            for h in [layer, *layer["heads"]]:
                close(h["first"] + h["rest"] + h["cross"], 1)
            for k in ("first", "rest", "cross", "bias", "rotary"):
                close(sum(h[k]*h["amount"] for h in layer["heads"])/layer["amount"], layer[k])
        print("  layer", ls[0]["layer"], "means",
              *(f"{k}={fmean(l[k] for l in ls):.5f}" for k in
                ("median_input_ratio", "first_cotangent", "first", "rest", "cross")),
              *(f"max_{k}={max(l[k] for l in ls):.6g}" for k in ("rotary", "bias")))


def integers(entries):
    # d is a power of two. Express each binary64 entry in units of 2^-1074.
    out = []
    for a in entries:
        n, d = a.as_integer_ratio()
        out.append(n << (1075 - d.bit_length()))
    return out


def matrix(entries):
    g = [[0]*68 for _ in range(68)]
    for (i, j), value in zip(PAIRS, entries, strict=True):
        g[i][j] = g[j][i] = value
    return g


def audit_query(z, base, row, q, sample):
    query = range(64, 65 if q == "single" else 68)
    u = row["queries"][q]

    def energy(g):
        return sum(g[i][j] for i in query for j in query)

    def add(parts):
        return [sum(vals) for vals in zip(*parts, strict=True)]

    groups = {k: integers(a) for k, a in zip(base["groups"], base["grams"], strict=True)}
    readout = groups["head"]
    full = matrix(add(groups.values()))
    keys, front = [{(j, h): integers(head[ix]) for j, layer in enumerate(z["grams"])
                    for h, head in enumerate(layer)} for ix in (0, 1)]
    lengths = {t: energy(matrix(g)) for t, g in keys.items()}
    initial = {t: energy(matrix(g)) for t, g in front.items()}
    i, j, third = sorted(keys, key=lambda t: (-lengths[t], t))[:3]
    f, second = sorted(front, key=lambda t: (-initial[t], t))[:2]
    assert lengths[i] > lengths[j] > lengths[third] and initial[f] > initial[second]
    assert [list(i), list(j), list(f)] == [u["largest"], u["next"], u["front"]]
    both = add(keys.values())
    attention = [groups[f"attn{l}"] for l in range(z["depth"]-2, z["depth"])]
    proxy = dict(head=readout, attention=add([readout, *attention]), keys=add([readout, both]),
                 earlier=add([readout, *[v for (l, h), v in keys.items() if l == 0]]),
                 last=add([readout, *[v for (l, h), v in keys.items() if l == 1]]),
                 keys_only=both, one=add([readout, keys[i]]), two=add([readout, keys[i], keys[j]]),
                 first_one=add([readout, front[f]]))

    def order(g, norm):
        d = [sum(g[i][j] for j in query) for i in IDS]
        assert energy(g) > 0 and min(norm[i][i] for i in IDS) > 0
        square = [Fraction(a*abs(a), norm[i][i]) for i, a in enumerate(d)]
        assert len(set(square)) == 64
        return sorted(IDS, key=lambda i: (-square[i], i))

    def bilinear(a, b):
        return sum(a[i]*b[j]*full[i][j] for i in IDS for j in IDS)

    target = order(full, full)
    assert target[:16] == u["methods"]["full"]["selected"]
    ref = {i: n for n, i in enumerate(target)}
    assert len(set(sample)) == 32
    for k, entries in proxy.items():
        g = matrix(entries)
        current = order(g, g)
        obs = u["methods"][k]
        assert current[:16] == obs["selected"]
        close(energy(g)/energy(full), obs["query_fraction"])
        inv = [(a, b) for a, b in combinations(current, 2) if ref[a] > ref[b]]
        assert len(inv) == obs["result"]["m"]
        assert sum(a in sample and b in sample for a, b in inv) == obs["sample"]
        for field, shift in (("raw", 0), ("cos", 1)):
            a, b = [[4*(i in indices[:16])-shift for i in IDS] for indices in (target, current)]
            dot = bilinear(a, b)
            x2, y2 = bilinear(a, a), bilinear(b, b)
            assert min(x2, y2) > 0
            prod = x2*y2
            val = obs["result"][field]
            close((1 if dot >= 0 else -1)*sqrt(dot*dot/prod), val)
            assert (val >= .8) == (dot >= 0 and 25*dot*dot >= 16*prod)
        if k == "keys":
            wrong = order(g, full)
            print(" ", q, f"pilot {obs['sample']} full {len(inv)} hits {obs['result']['overlap']}",
                  f"centered {obs['result']['cos']:.6f} raw {obs['result']['raw']:.6f}",
                  f"energy {obs['query_fraction']:.6f}",
                  "full row norms remove", sorted(set(current[:16]) - set(wrong[:16])),
                  "add", sorted(set(wrong[:16]) - set(current[:16])))


def match(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k, v in a.items():
            match(v, b[k])
    elif isinstance(a, (tuple, list)):
        for x, y in zip(a, b, strict=True):
            match(x, y)
    elif isinstance(a, float):
        close(a, b)
    else:
        assert a == b


def raw(name, row):
    old = row["model"] == "base"
    draw = read(X / "plans" / ("draws.json" if old else "transfer-draws.json"))
    match(key_report.file(S, name, row["model"], draw), row)
    filename = name + ".json.gz"
    z = json.loads(gzip.decompress((S / "keys" / filename).read_bytes()))
    base = json.loads(gzip.decompress((S / ("grams" if old else "transfer") / filename).read_bytes()))
    assert base["ids"] == list(range(68))
    for k in ("keys.py", "features.py", "contrasts.py", "transfer.py", "policy.py"):
        assert z["code"][k] == sha256((S / k).read_bytes()).hexdigest()
    assert z["initial_groups"] == [0]*68
    if old:
        assert row["loss"] == "letter"
        n = [r["n"] for r in read(S / "prepared.json")[z["key"]]["rows"]]
    else:
        rows = read(S / "transfer-inputs.json")["panels"][z["key"]]["rows"]
        n = [r["prefix"] + r["response"] - 1 for r in rows]
    print(name)
    for j, stats in enumerate(z["stats"]):
        x, d = stats["inputs_sq"], stats["cotangents_sq"]
        assert len({a[0] for a in x}) == 1
        for h, gram in enumerate(z["grams"][j]):
            diag = [a for (i, l), a in zip(PAIRS, gram[1]) if i == l]
            for i, a in enumerate(diag):
                close((1+x[i][0])*d[i][h][0], a)
                assert all(v == 0 for v in d[i][h][n[i]:])
        layer = row["inputs"][j]
        med = median(sqrt(x[i][0]/fmean(x[i][1:n[i]])) for i in IDS)
        print(f"  layer {layer['layer']} median ratio {layer['median_input_ratio']:.6f}",
              f"excluding padding {med:.6f} later slots {64*(len(x[0])-1)} real {sum(n[:64])-64}")
        if old and j == 1:
            h = layer["heads"][5]
            print("  head 5", *(f"{k}={h[k]:.6f}" for k in ("first", "rest", "cross")))
    for q in ("single", "average"):
        stem = name if old else z["key"]
        perm = draw[stem + "-" + q]["kendall"]
        assert sorted(perm) == list(IDS)
        audit_query(z, base, row, q, perm[:32])


if __name__ == "__main__":
    assert __debug__
    print("Kendall / centered / recall / exact / Kendall approvals")
    for cohort in ("old-training", "old-held", "transfer-70", "transfer-160"):
        data = read(R / f"keys-{cohort}.json")
        for query in ("single", "average"):
            summary(cohort, data, query)
        layers(data)
        if cohort == "old-training":
            print("Max saved intact discrepancy", max(max(r["tests"].values())
                                                       for r in data["answers"].values()))
        for name in SAMPLES:
            if name in data["answers"]:
                raw(name, data["answers"][name])
    for label, group in read(R / "effects.json")["interventions"]["single"].items():
        if label != "length":
            print("Original intervention", label, "head Kendall", group["head"]["kendall"]["good"],
                  "centered in changed metric", group["head"]["direction"]["good"])
