"""CPU-only review of the 26 frozen numerical Qwen receipts. Standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
import gzip
import json
from math import exp, fsum, isfinite, log, sqrt
from pathlib import Path

import archive
from moments import angle, certify, moments, near, predict, project

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT.parent/"tc-overnight"


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def unpack(values):
    it = iter(values)
    g = [[None]*68 for _ in range(68)]
    for i in range(68):
        for j in range(i, 68):
            g[i][j] = g[j][i] = next(it)
            assert isfinite(g[i][j])
    assert next(it, None) is None
    return g


def fold(values):
    v = 0.
    for x in values:
        v += x
    return v


def receipt(raw, audit):
    assert raw["groups"] == ["readout", "input", "cross", "small"]+[
        f"{p}{j}" for j in range(24) for p in ("attention", "mlp")]
    packed = raw["grams"]
    head = unpack(packed[0])
    full = unpack(fold(col) for col in zip(*packed, strict=True))
    # Query-only energy uses one or all four queries, counting repeats.
    # Unlike the complete Gram, this proxy omits the tied cross term.
    for n, depth in zip((1, 4), audit["depth"], strict=True):
        e = [sum(F(x) for x in (row[-10:-9] if n == 1 else row[-10:]))
             for row in packed]
        if n == 4:
            e = [2*x-sum(F(row[k]) for k in (-10, -6, -3, -1))
                 for x, row in zip(e, packed)]
        e[2] = F(0)
        assert min(e) >= 0 and sum(e) > 0
        assert depth == next((j for j in range(24)
                              if 10*(e[0]+sum(e[52-2*j:])) >= 9*sum(e)), 24)
    controls, components = [], []
    for block in raw["audit"]["control"]:
        i = block["index"]
        for j, values in enumerate(block["values"], i):
            k = 68*i-i*(i-1)//2+j-i
            g = [v[k] for v in packed]
            norm = sqrt(full[i][i]*full[j][j])
            controls.append(abs(fsum(values)-full[i][j])/norm)
            old = [*values[:2], values[2]+values[3], *values[4:]]
            new = g[:4]+[a+b for a, b in zip(g[4::2], g[5::2])]
            components.extend(abs(a-b)/norm for a, b in zip(old, new, strict=True))
    assert audit["controls"] == len(controls) == 12
    assert max(controls) == audit["direct"] < 1e-9
    assert max(components) == audit["components"] < 1e-9
    return certify(head), certify(full)


def describe(label, seq, stored):
    good = sum(y for y, _, _, _ in seq)
    pos = sum(p for _, p, _, _ in seq)
    miss = sum(p and not y for y, p, _, _ in seq)
    rejected = sum(y and not p for y, p, _, _ in seq)
    assert [len(seq), good, pos, miss, rejected] == [
        stored[z] for z in ("n", "good", "positive", "miss", "reject_good")]
    errors = [e for _, _, e, _ in seq]
    near(fsum(errors)/len(seq), stored["bias"])
    near(fsum(map(abs, errors))/len(seq), stored["mae"])
    near(max(map(abs, errors)), stored["max_error"])
    print(label, "pairs", len(seq), "below", len(seq)-good, "predicted", pos, "miss", miss)
    for dim in (64, 1024):
        test = stored[str(dim)]
        approved = [(y, risk[dim][1]) for y, _, _, risk in seq if risk[dim][0]]
        wrong = sum(not y for y, _ in approved)
        budget = fsum(x for _, x in approved)
        assert len(approved) == test["n"] and wrong == test["wrong"]
        near(budget, test["risk"])
        print(" ", dim, "releases", len(approved), "miss", wrong, "sum of bounds", f"{budget:.9f}")


def tails(stats, summary):
    assert len(stats) == summary["regular_panels"] == 24
    a, b = (fsum(col)/len(stats) for col in zip(*stats))
    near(a, summary["squared"])
    near(b, summary["signed"])
    print("24 panels mean squared and signed", f"{a:.10f}", f"{b:.10f}")
    for dim in (64, 1024):
        q = 1/dim
        assert q < a < 1
        kl = a*log(a/q)+(1-a)*log((1-a)/(1-q))
        squared, signed = exp(-32*kl), min(1, 1/(2016*dim*b*b))
        test = summary["regular_tails"][str(dim)]
        near(squared, test["squared_tail"])
        near(signed, test["signed_two_sided"])
        print(dim, "matching and signed bounds", f"{squared:.9f}", f"{signed:.9f}")


def main():
    rays = read(ROOT/"span/rays.json")
    labels = read(ROOT/"span/qwen-classes.json")
    results = read(ROOT/"span/qwen-rays.json.gz")
    checked = read(ROOT/"selection/results/qwen-checked.json")
    orient = read(ROOT/"selection/results/orientation-qwen.json")
    pins = read(ROOT/"plans/qwen-pins.json")
    assert len(rays) == len(labels) == len(results["data"]) == len(orient["panels"]) == 26
    assert digest(ROOT/"selection/check_qwen.py") == checked["driver"]
    for file, value in checked["inputs"].items():
        assert digest(ROOT/("span" if file.endswith(".gz") else "selection/results")/file) == value
    for name, value in checked["code"].items():
        folder = [ROOT/"selection", ROOT/"plans", ROOT/"worker", OLD/"t", OLD/"checks"]
        assert any((d/name).is_file() and digest(d/name) == value for d in folder)
    counts, paths, limits = Counter(), Counter(), Counter()
    decisions, groups, stats = sha256(), defaultdict(list), []
    approved, controls = [], 0
    print("idx pairs below span beyond_old span_miss full_rank")
    for i, old in enumerate(rays):
        name = f"final-{i:02}"
        path = ROOT/"selection/qwen"/(name+".json.gz")
        new, audit = results["data"][i], checked["rows"][str(i)]
        o, label = orient["panels"][name], labels[i]
        fingerprint = digest(path)
        assert all(v["sha256"] == fingerprint for v in (new, audit, o, label))
        raw = read(path)
        assert raw["subject"] == new["subject"] == old["subject"] == pins["subjects"][i]
        assert raw["idx"] == new["idx"] == old["idx"] == label["idx"] == i
        assert raw["ids"] == pins["training"][i] and raw["validation"] == pins["four"][i]
        assert raw["code"] == checked["code"]
        (h, t, head), (m, s, full) = receipt(raw, audit)
        del raw
        controls += audit["controls"]
        assert head == full and len(full) == label["retained_labelled"]
        assert [r for r in full if len(r)>1] == label["repeated"] == o.get("duplicates", [])
        archive.paths(old, new, ((h, t), (m, s)), paths)
        env = archive.envelopes(old, new, "head", h, t)
        env.update(archive.envelopes(old, new, "full", m, s))
        env.update(archive.anchors(old, new, m, s))
        if i == 14:
            d, h0 = old["d"]["full"], archive.sym(old["H"]["full"])
            assert old["n"]["full"][2] == d[2][2] == h0[2][2]
            assert F(d[2][0])-h0[2][0] == F(1, 2**40)
        for key, x in env.items():
            limits[key] = max(limits[key], x)
        screen = archive.screen(old)
        in_span = archive.membership_span(old["sets"])
        gram = archive.sym(old["gram"])
        outcome = moments(m)
        projected = project(m, s, full, o["test"])
        classes = projected[3]
        single = [[r] for c in classes for r in c]
        regular = len(full) == 68
        if regular:
            stats.append(projected[4])
        else:
            assert o["grouped"].keys() == o["pairs"].keys()
            print("  distinct queries, active rows, hidden classes",
                  o["test"]["n_query"], len(single), len(classes))
        assert o["pairs"].keys() == old["entries"].keys()
        rows = Counter()
        for key in sorted(old["entries"], key=lambda k: tuple(map(int, k.split("-")))):
            a, b = map(int, key.split("-"))
            item, ref = old["entries"][key], new["records"][key]
            flags = item["flags"]
            assert all(flags[k] == v for k, v in screen(a, b).items())
            assert flags["union"] == (flags["span_residual"] or flags["old"])
            assert all(v == ref["tests"][k] for k, v in flags.items())
            bit_order = ("single_raw", "span_raw", "span_residual", "old", "union")
            bits = "".join(str(int(flags[k])) for k in bit_order)
            decisions.update(f"{i:02} {a:016x} {b:016x} {bits}\n".encode())
            stored = in_span(a) and in_span(b)
            assert stored == ref["measured"] == (item["stored"] is not None)
            actual, good = angle(*outcome(a, b))
            raw_angle, raw_ok = angle(*outcome(a, b, False))
            near(actual, ref["cos"])
            near(raw_angle, ref["raw"])
            assert good == ref["good"] and raw_ok == ref["raw_good"]
            if stored:
                j, k = item["stored"]
                assert (old["sets"][j], old["sets"][k]) == (a, b)
                x, y, z = archive.center(gram, j, k)
                assert good == (min(x, y)>0 and z>=0 and 25*z*z >= 16*x*y)
            rows.update(dict(pairs=1, good=good, raw=raw_ok, stored=stored))
            for rule, decision in flags.items():
                rows[rule] += decision
                rows[rule+"_wrong"] += decision and not good
                rows["new_"+rule] += decision and not stored
                rows["new_"+rule+"_wrong"] += decision and not good and not stored
            if flags["span_residual"]:
                approved.append(actual)
            for version, units in ([("pairs", single)] if regular else
                                   [("pairs", single), ("grouped", classes)]):
                entry = o[version][key]
                near(actual, entry["actual"])
                assert entry["good"] == good
                pred, positive, risks = predict(a, b, projected, units, entry)
                near(pred-actual, entry["error"])
                if version == "grouped" and len(classes) == 1:
                    assert pred == actual and entry["variance1"] == 0
                rec = (good, positive, pred-actual, risks)
                group = "regular" if regular else ("duplicates" if version == "pairs" else "grouped")
                groups[group].append(rec)
                if not good and risks[1024][0]:
                    print("  wrong", old["subject"], key, "raw actual pred risk64 risk1024",
                          *(f"{x:.10f}" for x in (raw_angle, actual, pred, risks[64][1], risks[1024][1])))
                    assert i == 23 and key == "1243097023054938181-1387209977738924071"
                    assert not any(flags.values())
        assert all(new["counts"].get(k, 0) == v for k, v in rows.items())
        assert rows["pairs"] == audit["pairs"]
        counts.update(rows)
        print(f"{i:02}", rows["pairs"], rows["pairs"]-rows["good"], rows["span_residual"],
              rows["new_span_residual"], rows["span_residual_wrong"], len(full))
    assert decisions.hexdigest() == read(ROOT/"span/replay.json")["decisions_sha256"]
    assert controls == checked["controls"] == 312
    assert results["total"] == checked["counts"]
    assert all(results["total"][k] == v for k, v in counts.items())
    print("archived decision digest", decisions.hexdigest())
    print("ray states", dict(paths))
    print("normalized maxima", " ".join(f"{k}={v:.9g}" for k, v in limits.items()))
    print("controls", controls, "stored", counts["stored"], "raw below", counts["pairs"]-counts["raw"])
    print("span approved, beyond old, wrong, minimum", len(approved), counts["new_span_residual"],
          counts["span_residual_wrong"], f"{min(approved):.10f}")
    groups["archive"] = groups["regular"]+groups["duplicates"]
    groups["combined"] = groups["regular"]+groups["grouped"]
    for k, seq in groups.items():
        describe(k, seq, orient["summary"]["directions"][k])
    tails(stats, orient["summary"])


if __name__ == "__main__":
    assert __debug__
    main()
