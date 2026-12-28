"""Analyze the retained symmetric Gram tables, without any model or text."""
import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
import policy as p

try:
    from night_guard import poll
except ImportError:
    def poll():
        pass


def agreement(head, active, g, intact, original):
    a = p.compare(head, active, g)
    b = p.compare(head, active, intact)
    c = p.compare(active, original, intact)
    return [a["tau"], a["overlap"], a["cos"], b["cos"], c["tau"], c["overlap"],
            c["cos"], a["raw"], b["raw"], c["raw"]]


FIELDS = ("tau", "overlap", "active_cos", "intact_cos", "new_vs_full_tau",
          "new_vs_full_overlap", "new_vs_full_cos", "active_raw", "intact_raw",
          "new_vs_full_raw")


def metrics(grams):
    full = grams.sum(0)
    pieces = np.stack([grams[3+2*j:5+2*j].sum(0) for j in range(6)])
    fixed = grams[:3].sum(0)
    for mask in range(64):
        g = fixed.copy()
        for j in range(6):
            if mask & (1 << j):
                g += pieces[j]
        if mask == 63:
            assert np.allclose(g, full, rtol=1e-12, atol=1e-12*np.max(np.abs(full)))
            g = full
        yield f"mask{mask:02}", g
    for name, idx in (("drop-attn", range(3, 15, 2)), ("drop-mlp", range(4, 15, 2)),
                      ("drop-embedding", [1]), ("drop-final", [2])):
        yield name, grams[[i for i in range(15) if i not in idx]].sum(0)
    yield "readout", grams[0]
    yield "readout-final", grams[[0, 2]].sum(0)
    for j in range(1, 7):
        yield "bottom"+str(j), grams[0]+pieces[:j].sum(0)
        yield "top"+str(j), grams[0]+pieces[-j:].sum(0)


def shapley(a):
    # Uniform average over all orders of adding six whole blocks.
    v = np.array([a[f"mask{idx:02}"] for idx in range(64)], dtype=np.float64)
    z = np.zeros((6, len(FIELDS)))
    for j in range(6):
        for mask in range(64):
            if not mask & (1 << j):
                z[j] += (v[mask | (1 << j)]-v[mask])/(6*comb(5, mask.bit_count()))
    out = []
    for l, col in enumerate(z.T):
        if np.isnan(col).any():
            out.append(None)
        else:
            assert abs(col.sum()-v[63, l]+v[0, l]) < 1e-10
            out.append(col.tolist())
    return out


def controls(meta, q, h, f, full):
    target = meta[64:65 if q == "single" else 68]
    hit = [sum(u["label"] == t["label"] for t in target) for u in meta[:64]]
    length = [-sum(abs(min(6, u["answer_tokens"])-min(6, t["answer_tokens"])) for t in target)
              for u in meta[:64]]
    out = {}
    for name, ctrl in (("letter", hit), ("length", length)):
        a = p.order(ctrl)
        out[name] = {key: p.compare(a, order, full) for key, order in (("head", h), ("full", f))}
    out["first_letter"] = {name: sum(meta[i]["label"] == meta[64]["label"] for i in order[:16])
                           for name, order in (("head", h), ("full", f))}
    # Partition all ordered comparisons by the relation between the two labels.
    idf = {i: j for j, i in enumerate(f)}
    m = np.zeros((2, 2), dtype=int)
    for j, i in enumerate(h):
        for t in h[j+1:]:
            m[int(meta[i]["label"] == meta[t]["label"]), int(idf[i] > idf[t])] += 1
    assert m.sum() == 2016 and m[1].sum() == 480
    out["different_same_by_agreed_reversed"] = m.tolist()
    return out


def audit(rec, g):
    if not rec["audit"]:
        return None
    a = rec["audit"]
    z = a["ids"]
    assert z == [0, 1, 16, 63, 64, 65, 66, 67]
    assert [rec["losses"][j] for j in z] == a["losses"]
    base = g[:, z][:, :, z]
    direct = np.empty_like(base)
    i, j = np.triu_indices(len(z))
    direct[:, i, j] = direct[:, j, i] = a["direct"]
    out = {}
    for k, x, y in (("full", base.sum(0), direct.sum(0)), ("head", base[0], direct[0])):
        d = x.diagonal()
        diff = np.abs(x-y)/np.sqrt(np.outer(d, d))
        assert np.isclose(diff.max(), a["errors"][k]["all"], rtol=1e-10, atol=1e-15)
        out[k] = dict(all=float(diff.max()), candidate_length=float(diff[:4, :4].diagonal().max()),
                      query_gram=float(diff[4:, 4:].max()), dots=float(diff[:4, 4:].max()),
                      passes=bool(diff.max() <= 1/1024))
    return out


def spectral_check(g):
    worst = 0.0
    for a in g:
        e = np.linalg.eigvalsh(a)
        assert e[-1] > 0
        worst = min(worst, float(e[0]/e[-1]))
    assert worst >= -1e-10
    return worst


def run_one(folder, key, loss, with_stops, draw, meta):
    path = folder/f"{key}-{loss}.json.gz"
    rec, g = p.read(path)
    assert rec["key"] == key and rec["loss"] == loss and rec["ids"] == list(range(68))
    assert rec["stop"] is None
    full = g.sum(0)
    audit_result = audit(rec, g)
    assert bool(audit_result) == key.endswith("0")
    stops = {}
    if with_stops and key.endswith("0"):
        for mode in ("attn", "mlp"):
            r, m = p.read(folder/f"{key}-{loss}-{mode}.json.gz")
            assert r["stop"] == mode and r["key"] == key and r["loss"] == loss
            assert r["ids"] == rec["ids"] and r["losses"] == rec["losses"]
            assert np.array_equal(m[0], g[0])
            spectral_check(m)
            stops[mode] = m.sum(0)
    spec = spectral_check(g)
    for q in p.QUERIES:
        name = f"{key}-{loss}-{q}"
        a = p.one(g, q, draw[name])
        a.update(name=name, audit=audit_result, psd_ratio=spec)
        h, f = a["head_order"], a["full_order"]
        a["controls"] = controls(meta[key]["rows"], q, h, f, full)
        b = {}
        for k, active in metrics(g):
            winner = p.order(p.score(active, q))
            if k in ("readout", "mask63"):
                assert winner == (h if k == "readout" else f)
            b[k] = agreement(h, winner, active, full, f)
        for k, active in stops.items():
            b["stop-"+k] = agreement(h, p.order(p.score(active, q)), active, full, f)
        a["shapley"] = shapley(b)
        yield name, a, b


def aggregate(items):
    out = {}
    for name in set.union(*(set(v) for v in items)):
        vals = np.array([v[name] for v in items if name in v], dtype=np.float64)
        table = {}
        for field, col in zip(FIELDS, vals.T, strict=True):
            defined = col[np.isfinite(col)]
            threshold = 0.5 if "tau" in field else (12 if "overlap" in field else 0.8)
            table[field] = dict(total=len(col), valid=len(defined), hits=int((defined >= threshold).sum()),
                                mean=float(defined.mean()) if len(defined) else None)
        out[name] = table
    return out


def emit(path, data):
    raw = (json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()
    if path.suffix == ".gz":
        raw = gzip.compress(raw, compresslevel=5, mtime=0)
    if path.exists():
        if path.suffix == ".gz":
            assert gzip.decompress(path.read_bytes()) == gzip.decompress(raw)
        else:
            assert path.read_bytes() == raw
    else:
        with path.open("xb") as f:
            f.write(raw)
    print(path.name, sha256(path.read_bytes()).hexdigest())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base", type=Path, help="Directory containing prepared.json")
    ap.add_argument("draws", type=Path)
    ap.add_argument("folder", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--count", type=int, default=8)
    ap.add_argument("--no-stops", action="store_true")
    ns = ap.parse_args()
    poll()
    ns.output.mkdir(exist_ok=True)
    assert sha256(ns.draws.read_bytes()).hexdigest() == "e7e48c887275b1b4942a44acf6c8cabff13e7ce251a4027a7a32706c26340747"
    meta = json.loads((ns.base/"prepared.json").read_bytes())
    draw = json.loads(ns.draws.read_bytes())
    rows, interventions = {}, {}
    for key, loss in p.tasks(ns.count):
        poll()
        for name, a, b in run_one(ns.folder, key, loss, not ns.no_stops, draw, meta):
            rows[name] = a
            interventions[name] = b
    totals = {}
    aggregates = {}
    for loss in p.LOSSES:
        for query in p.QUERIES:
            group = loss+"-"+query
            names = [k for k in rows if k.endswith(group)]
            totals[group] = p.summary([rows[k] for k in names])
            aggregates[group] = aggregate([interventions[k] for k in names])
            for kind in p.CORPORA:
                totals[kind+"-"+group] = p.summary([rows[k] for k in names if k.startswith(kind)])
    emit(ns.output/"requests.json", rows)
    emit(ns.output/"interventions.json.gz", dict(fields=FIELDS, rows=interventions))
    emit(ns.output/"summary.json", totals)
    emit(ns.output/"mechanism.json.gz", aggregates)


if __name__ == "__main__":
    assert __debug__
    main()
