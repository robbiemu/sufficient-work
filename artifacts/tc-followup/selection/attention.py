"""Readout plus the last two attention groups. Evaluation frozen after the first two panels."""
import argparse
from pathlib import Path
import json

import numpy as np
import policy as p
from evaluate import emit, poll


def indices(test):
    return {"head": [0], "attention45": [0, 11, 13], "last": [0, 13],
            "blocks45": [0, 11, 12, 13, 14],
            "omit45": [i for i in range(15) if i not in (11, 13)]}[test]


def energy(g):
    w = g[:, :64, :64]
    trace = w.diagonal(axis1=1, axis2=2).sum(1)
    center = trace-w.sum((1, 2))/64
    assert np.min(center) >= 0
    return {"raw": (trace/trace.sum()).tolist(), "center": (center/center.sum()).tolist()}


def compare(g, q, draw):
    full = g.sum(0)
    f = p.score(full, q)
    refs = p.order(f)
    z = {}
    for name in ("head", "attention45", "last", "blocks45", "omit45"):
        proxy = g[indices(name)].sum(0)
        h = p.score(proxy, q)
        order = p.order(h)
        actual = p.compare(order, refs, full)
        w = p.vector(order)
        visible = float(w @ proxy[:64, :64] @ w)
        gates = p.decision(h, f, draw, actual, visible > 0)
        z[name] = dict(targets=actual, decision=gates, proxy_order=order,
                       proxy_cos=p.compare(order, refs, proxy)["cos"], visible_sq=visible)
    return z


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("draws", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--count", default=8, type=int)
    a = ap.parse_args()
    a.out.mkdir(exist_ok=True)
    draws = json.loads(a.draws.read_bytes())
    out, shares, totals = {}, {}, {}
    for k, loss in p.tasks(a.count):
        poll()
        tag = k+"-"+loss
        rec, g = p.read(a.folder/(tag+".json.gz"))
        assert rec["key"] == k and rec["loss"] == loss and rec["ids"] == list(range(68))
        shares[tag] = energy(g)
        for q in p.QUERIES:
            name = tag+"-"+q
            out[name] = compare(g, q, draws[name])
    for loss in p.LOSSES:
        for q in p.QUERIES:
            for setname, start, end in (("development", 0, 2), ("held", 2, a.count)):
                if start >= end:
                    continue
                s = [f"{k}-{loss}-{q}" for k, l in p.tasks(end) if loss == l and int(k[-1]) >= start]
                totals[setname+"-"+loss+"-"+q] = {
                    method: p.summary([out[k][method] for k in s]) for method in out[s[0]]}
    emit(a.out/"attention.json.gz", dict(requests=out, energy=shares, groups=p.GROUPS))
    emit(a.out/"attention-summary.json", totals)


if __name__ == "__main__":
    main()
