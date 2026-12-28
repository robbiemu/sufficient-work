"""Fixed-set information comparison using small numerical receipts only."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
import policy as p
from evaluate import poll

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"probes"))
import screen
import diagnostic as dg


E = Q(1, 1024)


def packed_integer(mat):
    pairs = [[x.as_integer_ratio() for x in row] for row in mat]
    scale = max(d for row in pairs for _, d in row)
    return np.array([[n*(scale//d) for n, d in row] for row in pairs], dtype=object), scale


def positive(mat):
    """An exact certificate using an approximate inverse square root."""
    m, scale = packed_integer(mat)
    n = len(m)
    assert m.shape == (n, n) and np.array_equal(m.T, m)
    # Proposed congruence only. The dominance check uses exact integer operations.
    a = np.linalg.inv(np.linalg.cholesky(mat))
    c = np.rint(a*2**48).astype(np.int64).astype(object)
    assert np.all(np.abs(a) < 2**14)
    h = c @ m @ c.T
    assert type(h[0, 0]) is int and np.array_equal(h, h.T)
    assert all(2*h[i, i] > sum(abs(v) for v in h[i]) for i in range(n))
    return m, scale


def moments(m, scale, w):
    v = np.array([[int(4*x) for x in row] for row in w], dtype=object)
    h = v @ m[:64, :64] @ v.T
    return tuple(Q(t, 16*scale) for t in (h[0, 0], h[1, 1], h[0, 1]))


def order_exact(m, query):
    # Common positive normalizer cancels. Descending signed squares preserve ties.
    d = 1 if query == "single" else 4
    vals = []
    for i in range(64):
        t = sum(m[i, 64:64+d])
        assert m[i, i] > 0
        vals.append(Q(t*abs(t), m[i, i]))
    return sorted(range(64), key=lambda i: (-vals[i], i))


def args(g):
    return g[:64, 64:], g.diagonal()[:64], g[64:, 64:]


def classify(table, first, second):
    w = screen.weights(first, second)
    x, y, z = moments(*table, w)
    assert min(x, y) > 0
    return z >= 0 and 25*z*z >= 16*x*y


def batch(grams, clocks):
    full = grams.sum(0)
    out = {}

    def work(category, f, *arguments):
        t = perf_counter()
        val = f(*arguments)
        clocks[category] += perf_counter()-t
        return val

    center = work("positive", positive, full)
    base = {str(e): work("review_setup"+str(e), dg.prepare, *args(full), e) for e in (Q(), E)}
    core = work("main_setup", screen.Gram, *args(full), E)
    assert core.ok and all(q.feasible for q in base.values())
    for proxy, idx in [("head", [0]), ("attention", [0, 11, 13])]:
        poll()
        h = grams[idx].sum(0)
        rest = grams[[i for i in range(len(grams)) if i not in idx]].sum(0)
        extra = work("block_setup", screen.Gram, *args(rest), E)
        assert extra.ok
        visible = work("positive", positive, h)
        hidden = work("positive", positive, rest)
        union = visible[0]*hidden[1]+hidden[0]*visible[1], visible[1]*hidden[1]
        for q in p.QUERIES:
            a, b = p.order(p.score(h, q)), p.order(p.score(full, q))
            assert order_exact(center[0], q) == b == order_exact(union[0], q)
            assert order_exact(visible[0], q) == a
            first, second = a[:16], b[:16]
            true = p.compare(a, b, full)
            ok = true["cos"] >= .8
            assert ok == classify(center, first, second) == classify(union, first, second)
            review = {k: work("review_request"+k, v.check, first, second) for k, v in base.items()}
            main = work("main_request", core.decide, first, second)
            projection = work("block_moments", moments, *visible, screen.weights(first, second))
            split = work("block_request", extra.decide, first, second, projection)
            row = dict(head=first, full=second, actual=true, good=ok,
                       review=review, core=main, split=split)
            for result in (main, split):
                assert ok or result["exact"]["answer"] != "guaranteed"
                assert ok or result["box"] != "guaranteed"
            for e in review:
                for yes in review[e].values():
                    assert ok or not yes
                    assert not yes or main["exact"]["answer"] != "adverse"
            out[proxy+"-"+q] = row
    return out


def summary(rows):
    def count(group):
        g = dict(n=len(group), good=sum(i["good"] for i in group))
        for name in ("core", "split"):
            for variant in ("exact", "box"):
                def state(x):
                    r = x[name]
                    return r["exact"]["answer"] if variant == "exact" else r["box"]
                g[name+"_"+variant] = {k: sum(state(r) == k for r in group)
                    for k in ("guaranteed", "adverse", "unknown")}
            g[name+"_L0"] = sum(x[name]["exact"]["L_zero"] for x in group)
        for e in ("0", "1/1024"):
            for k in ("single_raw", "span_raw", "span_residual"):
                g[k+"_"+e] = sum(x["review"][e][k] for x in group)
        g["correct_box_union"] = sum(
            x["review"]["1/1024"]["span_residual"] or x["core"]["box"] == "guaranteed"
            for x in group)
        return g
    return {f"{group}-{proxy}-{q}": count([r for key, r in rows.items()
            if key.endswith("-"+proxy+"-"+q) and (int(key.split("-")[0][-1]) >= low)])
            for group, low in (("all", 0), ("held", 2)) for proxy in ("head", "attention")
            for q in p.QUERIES}


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--clock", type=Path)
    a = ap.parse_args()
    clocks = defaultdict(float)
    rows = {}
    tic = perf_counter()
    for k, loss in p.tasks():
        poll()
        start = perf_counter()
        meta, g = p.read(a.folder/f"{k}-{loss}.json.gz")
        assert meta["key"] == k and meta["loss"] == loss and meta["ids"] == list(range(68))
        clocks["read"] += perf_counter()-start
        for suffix, entry in batch(g, clocks).items():
            rows[f"{k}-{loss}-{suffix}"] = entry
    assert len(rows) == 256
    payload = dict(rows=rows, summary=summary(rows))
    clocks["total"] = perf_counter()-tic
    for path, value in [(a.output, payload), (a.clock, dict(clocks))]:
        if path is None:
            continue
        data = (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()
        with path.open("xb") as f:
            f.write(data)
        print(path.name, sha256(data).hexdigest(), flush=True)


if __name__ == "__main__":
    assert __debug__
    run()
