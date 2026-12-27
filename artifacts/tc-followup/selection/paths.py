"""Separate parameter rescalings from stopping cotangents, always reselecting."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import policy as p
from attention import compare, energy
from evaluate import emit, poll

PARTS = ("query", "key", "value", "output", "inputnorm", "output_bias")
TRIALS = tuple(range(-10, 11))
BLOCKS = ("readout", "all_qk", "late_qk", "vo")
CONTRASTS = ("intact", "query", "key", "value", "length")


def pieces(rec):
    n = len(rec["ids"])
    idx = np.triu_indices(n)
    z = np.empty((len(rec["pieces"]), n, n))
    z[:, *idx] = z[:, idx[1], idx[0]] = rec["component_grams"]
    assert rec["pieces"] == [f"{j}-{kind}" for j in range(6) for kind in PARTS]
    return z.reshape(6, len(PARTS), n, n)


def change(g, z, mode, j):
    # Positive t=2**j preserves model outputs in real arithmetic.
    t = 2.**(2*j)
    h = g.copy()
    if mode == "readout":
        h[0] *= t
        h[2] /= t
        return h
    for i, (q, k, v, out, norm, bias) in enumerate(z):
        if mode == "late_qk" and i < 4:
            continue
        if mode == "vo":
            transformed = (q+k)+(v/t+((out-bias)*t+bias))+norm
        else:
            assert mode in ("all_qk", "late_qk")
            transformed = q/t+k*t+v+out+norm
        h[3+2*i] = transformed
    return h


def measurements(g, z, mode):
    intact = g.sum(0)
    out = {}
    for q in p.QUERIES:
        head = p.order(p.score(g[0], q))
        initial = p.order(p.score(intact, q))
        path = {}
        for j in TRIALS:
            data = change(g, z, mode, j)
            now = data.sum(0)
            assert head == p.order(p.score(data[0], q))
            fresh = p.order(p.score(now, q))
            if not j:
                assert np.allclose(now, intact, rtol=1e-11, atol=np.max(np.abs(intact))*1e-13)
                assert fresh == initial
            path[j] = dict(head=p.compare(head, fresh, now), intact=p.compare(head, fresh, intact),
                           move=p.compare(fresh, initial, intact),
                           current_vs_old=p.compare(fresh, initial, now), current=fresh)
        out[q] = path
    return out


def path_summary(rows):
    out = {}
    for rule in ("kendall", "recall", "direction", "exact"):
        matrix = np.array([[p.good(rule, row[j]["head"]) for j in TRIALS] for row in rows])
        drop = (matrix[:, :-1] & ~matrix[:, 1:])
        starts = Counter(str(next((j for i, j in enumerate(TRIALS) if all(row[i:])), "none"))
                         for row in matrix)
        out[rule] = dict(counts=matrix.sum(0).tolist(), n=len(rows), eventual=dict(starts),
                         changed=int((matrix.max(1) != matrix.min(1)).sum()),
                         drop_count=int(drop.sum()), drops=int(drop.any(1).sum()))
    return out


def effect(rows):
    out = {}
    for key in ("head", "attention45"):
        out[key] = p.summary([z[key] for z in rows])
    for key in ("full_change_in_intact", "full_change_in_new", "head_change_in_intact"):
        out[key] = {}
        for m in ("tau", "cos", "raw", "overlap"):
            v = [z[key][m] for z in rows]
            out[key][m] = [min(v), float(np.mean(v)), max(v)]
    return out


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("out", type=Path)
    a = ap.parse_args()
    draws = json.loads((a.root.parent/"plans/draws.json").read_bytes())
    tracks = {name: {} for name in BLOCKS}
    effects = {name: {} for name in CONTRASTS}
    meta = json.loads((a.root/"prepared.json").read_bytes())
    counts, energies, comparisons = {}, {}, {}
    seen = []
    for key, loss in p.tasks():
        poll()
        tag = key+"-"+loss
        base, g = p.read(a.root/"grams"/(tag+".json.gz"))
        tracks["readout"][tag] = measurements(g, None, "readout")
        if not key.endswith("0"):
            continue
        for name in CONTRASTS:
            rec, altered = p.read(a.root/"contrasts"/f"{tag}-{name}.json.gz")
            assert rec["key"] == key and rec["loss"] == loss and rec["branch"] == name
            parts = pieces(rec)
            scale = max(abs(altered).max(), 1.)
            assert np.max(abs(parts[:, :5].sum(1)-altered[3::2])) < 1e-12*scale
            if name == "length":
                rows = rec["input"]["rows"]
                assert all(i["index"] == j["index"] and i["label"] == j["label"]
                           for i, j in zip(rows, meta[key]["rows"], strict=True))
                lengths = [[r["n"] for r in source] for source in (meta[key]["rows"], rows)]
                if loss == "letter":
                    seen.extend(e["prefix_sha256"] for e in rows)
                counts[key] = {
                    label: dict(truncated=sum(r["truncated"]>0 for r in by),
                                tokens=sum(r["n"] for r in by),
                                collisions=sum(r["cropped_choice_tie"] for r in by))
                    for label, by in (("old", meta[key]["rows"]), ("new", rows))}
                assert all(i <= j for i, j in zip(*lengths))
            else:
                assert rec["losses"] == base["losses"]
                assert np.array_equal(altered[0], g[0])
            if name in PARTS:
                assert not np.any(parts[:, PARTS.index(name)])
            if name == "intact":
                assert np.max(abs(altered-g)) < 1e-12*scale
                for mode in BLOCKS[1:]:
                    tracks[mode][tag] = measurements(g, parts, mode)
                col = parts[:, :, :64, :64]
                trace = col.trace(axis1=2, axis2=3)
                central = trace-col.sum((2, 3))/64
                full = g[:, :64, :64].sum(0)
                energies[tag] = dict(raw=(trace/full.trace()).tolist(),
                    center=(central/(full.trace()-full.sum()/64)).tolist(),
                    absolute=trace.tolist(), centered_absolute=central.tolist())
            effects[name][tag] = rec["requests"]
            for q in p.QUERIES:
                obj = rec["requests"][q]
                methods = compare(altered, q, draws[f"{tag}-{q}"])
                old = p.order(p.score(g.sum(0), q))
                assert obj["full_order"] == p.order(p.score(altered.sum(0), q))
                assert obj["head"]["proxy_order"] == methods["head"]["proxy_order"]
                for label in ("head", "attention45"):
                    assert obj[label]["decision"] == methods[label]["decision"]
                assert obj["full_change_in_intact"]["overlap"] == len(
                    set(obj["full_order"][:16]) & set(old[:16]))
                if name == "length":
                    comparisons[f"{tag}-{q}"] = {}
                    old_data = effects["intact"][tag][q]
                    for method in ("head", "attention45"):
                        trans = {}
                        for r in p.BUDGET:
                            old_d = old_data[method]["decision"][r]
                            now_d = obj[method]["decision"][r]
                            trans[r] = [int(old_d["good"]), int(now_d["good"]),
                                        int(old_d["approved"]), int(now_d["approved"])]
                        comparisons[f"{tag}-{q}"][method] = trans
    result = dict(steps=TRIALS, parts=PARTS, lengths=counts, energies=energies,
                  long_prefix_duplicates=len(seen)-len(set(seen)), length_transitions=comparisons,
                  gauge={}, interventions={})
    for q in p.QUERIES:
        result["gauge"][q] = {k: path_summary([v[q] for v in data.values()])
                              for k, data in tracks.items()}
        result["interventions"][q] = {k: effect([v[q] for v in data.values()])
                                      for k, data in effects.items()}
    emit(a.out/"gauges.json.gz", tracks)
    emit(a.out/"effects.json", result)
    for q in p.QUERIES:
        print(q)
        for mode, table in result["gauge"][q].items():
            print(mode, {k: [v["changed"], v["drops"]] for k, v in table.items()})
        for mode, table in result["interventions"][q].items():
            print(mode, table["head"]["kendall"]["good"], table["head"]["direction"]["good"],
                  table["attention45"]["kendall"]["good"], table["attention45"]["direction"]["good"])


if __name__ == "__main__":
    assert __debug__
    run()
