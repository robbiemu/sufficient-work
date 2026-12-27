"""Review the stored projections, using exact dyadic arithmetic for decisions."""
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import comb, copysign, isclose, sqrt
from pathlib import Path
from statistics import median
import sys

import numpy as np

X = Path("artifacts/tc-followup")
S = X / "selection"
P = X / "plans"
sys.path.insert(0, str(S))
import depth_report as archive

TASKS = dict(fresh=["bool", "math", "extract", "same"],
             transfer=[k + str(j) for j in range(1, 4)
                       for k in ("common", "quartz", "wiki", "program")])
QUERIES = dict(single=1, average=4)
UNIT = 2**192


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def close(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys(), (a.keys(), b.keys())
        for k in a:
            close(a[k], b[k])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            close(x, y)
    elif isinstance(a, float):
        assert isclose(a, b, abs_tol=2e-12, rel_tol=2e-12), (a, b)
    else:
        assert a == b, (a, b)


def unpack(data):
    # Decode by rows rather than using the collector's triangular index array.
    x = np.asarray(data, dtype=float)
    assert x.shape[-1] == 68*69//2 and np.isfinite(x).all()
    out = np.empty((*x.shape[:-1], 68, 68))
    j = 0
    for i in range(68):
        out[..., i, i:] = out[..., i:, i] = x[..., j:j+68-i]
        j += 68-i
    return out


def integer(x):
    scaled = np.ldexp(x, 192)
    assert np.isfinite(scaled).all() and (scaled == np.trunc(scaled)).all()
    return np.frompyfunc(int, 1, 1)(scaled)


def energy(g):
    block = g[:64, :64]
    return [block.trace()/(64*UNIT), (64*block.trace()-block.sum())/(4096*UNIT)]


def length(g, n):
    # n^2 times the squared length of the average query, in integer units.
    return g[64:64+n, 64:64+n].sum()


def rank(g, n):
    size = length(g, n)
    assert size > 0 and min(g.diagonal()[:64]) > 0
    values = [Fraction(d*abs(d), g[i, i]*size)
              for i, d in enumerate(g[:64, 64:64+n].sum(axis=1))]
    assert len(set(values)) == 64
    order = sorted(range(64), key=lambda i: (-values[i], i))
    scores = [copysign(sqrt(abs(values[i])), values[i]) for i in order]
    assert min(x-y for x, y in zip(scores, scores[1:])) > 1e-12
    return order


def discord(a, b, ids=range(64)):
    left = {x: j for j, x in enumerate(a)}
    right = {x: j for j, x in enumerate(b)}
    return sum((left[i] < left[j]) != (right[i] < right[j]) for i, j in combinations(ids, 2))


def compare(g, a, b):
    def cosine(xx, yy, xy):
        assert min(xx, yy) > 0 and xy*xy <= xx*yy
        c = copysign(sqrt((xy*xy)/(xx*yy)), xy)
        assert (c >= .8) == (xy >= 0 and 25*xy*xy >= 16*xx*yy)
        return c

    m = discord(a, b)
    x, y = a[:16], b[:16]
    hits = len(set(x) & set(y))
    z = g[:64, :64]
    sx, sy = z[:, x].sum(axis=1), z[:, y].sum(axis=1)
    xx, yy, xy = sx[x].sum(), sy[y].sum(), sx[y].sum()
    # Centered coefficients are +3 inside and -1 outside the selected set.
    cx, cy, total = 4*sx.sum(), 4*sy.sum(), z.sum()
    c = cosine(16*xx-2*cx+total, 16*yy-2*cy+total, 16*xy-cx-cy+total)
    return dict(m=m, tau=(1008-m)/1008, overlap=hits, perfect=hits == 16,
                raw=cosine(xx, yy, xy), cos=c)


def request(ref, blocks, q, priority, old):
    n = QUERIES[q]
    assert sorted(priority) == list(range(64))
    head, full = ref[0], ref.sum(axis=0)
    k, control, query = blocks.transpose(1, 0, 2, 3)
    depth = len(k)
    mass = length(full, n)
    steps = [length(head, n)]
    for gram in reversed(k):
        steps.append(steps[-1]+length(gram, n))
    assert 0 < min(steps) <= max(steps) <= mass
    d = next((i for i in range(depth) if 10*steps[i] >= 9*mass), depth)
    proxies = dict(head=head, last2=head+k[-2:].sum(0), all=head+k.sum(0),
                   control=head+control.sum(0), omit=full-k.sum(0),
                   choice=full if d == depth else head+k[depth-d:].sum(0), full=full)
    original = rank(full, n)
    tests = {}
    for name in [*proxies, "scale", "scale2"]:
        factor, target = 1, full
        proxy = proxies.get(name, head)
        if name in ("scale", "scale2"):
            start = 0 if name == "scale" else depth-2
            keys, queries = k[start:].sum(0), query[start:].sum(0)
            factor = 256
            target = 256*(full-keys-queries)+keys+65536*queries
        a, b = rank(proxy, n), original if factor == 1 else rank(target, n)
        m = compare(target, a, b)
        sub = discord(a, b, priority[:32])
        pilot = factor == 1 and name != "full" and (name != "choice" or d < depth)
        approved = pilot and sub <= 48
        tests[name] = dict(**m, first=a[:16], reference=b[:16], pilot=pilot,
            sub=sub, approved=approved, unfit=m["m"] > 504, wrong=approved and m["m"] > 504,
            ties=0, target_ties=0, query_fraction=factor*length(proxy, n)/length(target, n),
            full_rows=64-32*approved, intact=compare(full, b, original) if factor > 1 else None)
        if name == "head":
            if "methods" in old:
                item = old["methods"]["head"]
                assert item["selected"] == a[:16] and item["reference"] == b[:16]
                assert item["inversions"] == sub
                close(m, item["target"])
            else:
                assert old["full_order"] == b and old["head"]["order"] == a
                close(m, old["head"]["targets"])
    return dict(test=tests, energy_path=[v/mass for v in steps], depth=d)


def panel(tag, key, bank, draw, metadata, stats_hash):
    fresh = bank == "fresh"
    file = tag+"-"+key+".json.gz"
    path = S/bank/(tag+"-"+key+"-reference-reference.json.gz" if fresh else file)
    base, line = load(path), load(S/"depth"/file)
    depth = len(metadata["stats"])
    assert base["model"] == line["tag"] == tag and base["key"] == line["task"] == key
    assert base["ids"] == list(range(68)) and line["fresh"] == fresh
    assert len(base["losses"]) == 68 and np.isfinite(base["losses"]).all()
    assert base["groups"] == ["head", "embedding", "final"] + [
        f"{field}{i}" for i in range(depth) for field in ("attn", "mlp")]
    assert line["names"] == ["key", "control", "query"]
    assert line["code"] == {**metadata["code"], "line-statistics": stats_hash}
    assert line["reference"] == digest(path) and 0 <= line["error"] < 1e-10
    check_code(base)
    g, p = unpack(base.pop("grams")), unpack(line.pop("grams"))
    assert g.shape == (2*depth+3, 68, 68) and p.shape == (depth, 3, 68, 68)
    for piece in [*g, *p.reshape(-1, 68, 68)]:
        assert piece.trace() > 0 and np.linalg.eigvalsh(piece)[0] >= -1e-10*piece.trace()
    for i, (k, b, q) in enumerate(p):
        group = g[3+2*i]
        floor = min(np.linalg.eigvalsh(x)[0] for x in (group-k-q, group-b))/group.trace()
        assert floor >= -1e-10
        close(float(floor), line["gaps"][i])
    if not fresh:
        # A separate suffix acquisition isolates key and rotary subspaces.
        old = load(S/"keys"/file)
        check_code(old)
        assert old["reference"] == line["reference"] and old["rotary"] == 16
        assert old["types"] == ["all", "first", "rest", "rotary", "bias"]
        key_grams = unpack(np.asarray(old.pop("grams"))[:, :, [0, 3]].sum(1))
        for j, (all_keys, rotary) in enumerate(key_grams, start=depth-2):
            k, b, q = p[j]
            group = g[3+2*j]
            for remainder in (all_keys-rotary-k, all_keys-rotary-b, group-all_keys-q):
                assert np.linalg.eigvalsh(remainder)[0] >= -1e-10*group.trace()
    ref, blocks = integer(g), integer(p)
    total = energy(ref.sum(0))

    def fractions(a):
        return [v/t for v, t in zip(energy(a), total)]

    queries = {}
    for q in QUERIES:
        priority = draw[key][q] if fresh else draw[key+"-"+q]["kendall"]
        queries[q] = request(ref, blocks, q, priority, base["requests"][q])
    if (tag, key) == ("160", "common1"):
        t = queries["single"]["test"]["all"]
        weights = np.array([[int(i in t[label]) for i in range(64)]
                            for label in ("first", "reference")], dtype=object)
        for label, w, denom in [("raw", weights, 16), ("centered", 4*weights-1, 64)]:
            a, b = w @ ref.sum(0)[:64, :64] @ w.T
            print("160-common1", label, "norms and difference",
                  *(round(sqrt(v/UNIT)/denom, 8) for v in (a[0], b[1], a[0]+b[1]-2*a[1])))
    result = dict(source=digest(S/"depth"/file), reference=line["reference"], error=line["error"],
        head=fractions(ref[0]), layers=[[fractions(x) for x in row] for row in blocks],
        joint=fractions(ref[0]+blocks[:, 0].sum(0)), full=total, queries=queries)
    return result, {t: line[t] for t in ("setup", "collect", "check")}


def check_code(item):
    for filename, value in item["code"].items():
        paths = [folder/filename for folder in (S, P, X/"worker", X.parent/"tc-overnight/checks")]
        path, = [p for p in paths if p.is_file()]
        assert value == digest(path), path


def counts(rows, q, name):
    tests = [v["queries"][q]["test"][name] for v in rows]
    group = [t for t in tests if name != "choice" or t["pilot"]]
    ok = dict(kendall=lambda t: t["m"] <= 504, recall=lambda t: t["overlap"] >= 12,
              direction=lambda t: t["cos"] >= .8, exact=lambda t: t["overlap"] == 16)
    passed = [t for t in group if t["approved"]]
    out = dict(total=len(rows), n=len(group), forced=len(tests)-len(group),
               approved=len(passed), full_rows=64*len(rows)-32*len(passed))
    for label, test in ok.items():
        out[label] = sum(map(test, group))
        out["miss_"+label] = len(passed)-sum(map(test, passed))
    out["wrong"] = out["miss_kendall"]
    out["medians"] = {k: median(t[k] for t in group) if group else None
                      for k in ("tau", "cos", "raw", "overlap", "query_fraction")}
    return out


def main():
    _, upper, size, risk, _ = (X.parent/"tc-overnight/t/theory/uniform32.txt").read_text().split()
    assert int(size) == comb(64, 32)
    assert Fraction(int(upper), 13*int(size)) == Fraction(risk) < Fraction(1, 20)
    report = load(S/"results/depth-report.json.gz")
    assert set(report) == {"70", "160"}
    all_rows = {}
    for tag, depth, heads in [("70", 6, 8), ("160", 12, 12)]:
        path = S/"depth"/(tag+".json")
        meta, stats_hash = load(path), digest(path)
        check_code(meta)
        assert meta["model"] == tag and len(meta["stats"]) == depth
        assert all(len(l) == heads for l in meta["stats"])
        previous = load(S/"lines"/(tag+"-common0.json.gz"))
        assert previous["name"] == tag and previous["lines"][1] == "svd"
        assert previous["code"]["key_lines.py"] == meta["code"]["key_lines.py"]
        for i, layer in enumerate(meta["stats"][-2:]):
            for j, head in enumerate(layer):
                assert head == {k: previous["stats"][i][j][k] for k in head}
        del previous
        gap = min(z["gap"] for layer in meta["stats"] for z in layer)
        assert gap > 0 and report[tag].keys() == TASKS.keys()
        costs = Counter()
        for bank, keys in TASKS.items():
            draw = load(P/(bank+"-draws.json"))
            stored = report[tag][bank]
            assert set(stored["rows"]) == set(keys)
            rows = []
            for key in keys:
                row, times = panel(tag, key, bank, draw, meta, stats_hash)
                close(row, stored["rows"][key])
                close(row, archive.one(S, tag, key, draw, stats_hash))
                rows.append(row)
                all_rows[tag+"-"+key] = row
                costs.update(times)
            for q in QUERIES:
                summary = stored["summary"][q]
                close(archive.summary(list(stored["rows"].values()), q), summary)
                assert Counter(str(r["queries"][q]["depth"]) for r in rows) == summary["depths"]
                for k in ("head", "joint"):
                    close([median(r[k][j] for r in rows) for j in (0, 1)], summary[k+"_energy"])
                for name in rows[0]["queries"][q]["test"]:
                    close(counts(rows, q, name), summary[name])
                overall = counts(rows, q, "all")
                print(tag, bank, q, "all n kendall recall direction exact approved",
                      *(overall[k] for k in ("n", "kendall", "recall", "direction", "exact", "approved")))
        lines = depth*heads
        print(tag, "min gap", round(gap, 9), "basis", lines*48, "coordinates",
              lines*(64*heads+1), "readout", 50304*64*heads, "line products",
              lines*59*(48+64*heads+1))
        print(tag, "receipt seconds", {k: round(t, 6) for k, t in costs.items()})
    rows = list(all_rows.values())
    print("max reported contraction error", format(max(r["error"] for r in rows), ".6g"))
    fields = "n forced kendall recall direction exact approved wrong miss_direction miss_exact full_rows"
    for q in QUERIES:
        print(q, fields)
        for name in rows[0]["queries"][q]["test"]:
            entry = counts(rows, q, name)
            print(name, *(entry[k] for k in fields.split()))
        for name in ("scale", "scale2"):
            t = [v["queries"][q]["test"][name]["intact"] for v in rows]
            print(name, "reselected vs intact, kendall direction exact", sum(i["m"] <= 504 for i in t),
                  sum(i["cos"] >= .8 for i in t), sum(i["perfect"] for i in t))
        for tag in report:
            subset = [r for k, r in all_rows.items() if k.startswith(tag+"-")]
            tests = [row["queries"][q]["test"]["all"] for row in subset]
            stages = Counter(row["queries"][q]["depth"] for row in subset)
            print(tag, "depths", sorted(stages.items()), "median energy raw centered query",
                  *(round(median(v["joint"][i] for v in subset), 6) for i in [0, 1]),
                  round(median(t["query_fraction"] for t in tests), 6))
        print("all refusals or direction misses, sample total hits raw centered query share, added and dropped IDs")
        for label, row in all_rows.items():
            t = row["queries"][q]["test"]["all"]
            if not t["approved"] or t["cos"] < .8:
                a, b = set(t["first"]), set(t["reference"])
                print(label, t["sub"], t["m"], t["overlap"],
                      *(round(t[k], 8) for k in ("raw", "cos", "query_fraction")),
                      sorted(a-b), sorted(b-a))


if __name__ == "__main__":
    assert __debug__
    main()
