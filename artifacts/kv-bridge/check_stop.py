#!/usr/bin/env python3
"""Check the zero-pool counterexample and the lower-endpoint adapter on two full calls."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from lower_stop import predict
from replay_stop import DELTA, EPS, GRID, bennett_test, level_spend, li


def direct(w, v, v2, m, u, lower):
    """Construct every trial afresh from the sets without sorted events or incremental sums."""
    vmax = math.sqrt(max(v2[:m]))
    anchor = None
    for j, tau in enumerate(GRID):
        h = np.flatnonzero(w[:m] >= tau)
        a = np.flatnonzero((w[:m] < tau) & (w[:m] >= tau*u))
        known = np.r_[h, np.arange(m,len(w))]
        x = v[a]
        d = w[known].sum()
        n = w[known] @ v[known]
        q = w[known] @ v2[known]
        c = n / d
        v_sum = x.sum(0)
        out = (n + tau * v_sum) / (d + tau * len(a))
        if anchor is None and d/tau >= 1/EPS:
            anchor = j
        l = lower[a]
        if bennett_test(
            d, c, out, q, v_sum, v2[a].sum(), l.sum(), l@x, l@v2[a],
            len(a), tau, vmax, level_spend(anchor,j),
        ):
            return j
    return None


def check_edge():
    one, zero = np.ones(1), np.zeros(1)
    assert not bennett_test(1.,one,one,1.,zero,0.,0.,zero,0.,0,1.,0.,DELTA)
    assert bennett_test(1.,zero,zero,0.,zero,0.,0.,zero,0.,0,1.,0.,DELTA)
    assert bennett_test(1.,zero,zero,1.,zero,0.,0.,zero,0.,0,1.,0.,DELTA)
    for a in [None, *range(len(GRID))]:
        spends = [level_spend(a if a is not None and a<=j else None,j) for j in range(len(GRID))]
        assert sum(spends) <= DELTA + 1.e-15


def check_call(root, manifest, row):
    pidx, prompt = next((i,p) for i,p in enumerate(manifest["prompts"]) if p["id"] == row["prompt"])
    g = row["group"]
    layer = row["layer"]
    n, m, offset = row["n"], row["pool"], row["offset"]
    with np.load(root/prompt["id"]/f"layer_{layer:02d}.npz",allow_pickle=False) as data:
        q = li.decode(data["q"][offset,6*g:6*g+6])
        k = li.decode(data["k"][:n,g])
        v = li.decode(data["v"][:n,g])
    v2 = (v*v).sum(1)
    scores = q @ k.T / math.sqrt(q.shape[1])
    ws = np.exp(scores - scores.max(1)[:,None])
    seed = np.random.SeedSequence([7,pidx,layer,g,row["position"]])
    u = 1-np.random.Generator(np.random.PCG64(seed)).random(m)
    for h,w in enumerate(ws):
        expected = []
        for l in (np.zeros(m), .5*w[:m], w[:m]):
            actual = predict(w,v,v2,m,u,l)
            assert direct(w,v,v2,m,u,l) == actual
            expected.append(actual)
        assert expected[0] == row["methods"]["bennett_blind"]["levels"][h]
        assert expected[2] == row["methods"]["bennett"]["levels"][h]
        assert expected[0] >= expected[1] >= expected[2]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("captures",type=Path)
    ap.add_argument("manifest",type=Path)
    ap.add_argument("receipt",type=Path)
    args = ap.parse_args()
    check_edge()
    manifest = json.loads(args.manifest.read_bytes())
    rows = json.loads(args.receipt.read_bytes())["rows"]
    for row in (rows[0],rows[-1]):
        check_call(args.captures,manifest,row)
    print("3 boundary checks, 162 budget checks and 36 cap-endpoint schedules passed.")
