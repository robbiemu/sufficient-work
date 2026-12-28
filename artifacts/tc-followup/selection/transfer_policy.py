"""Policy locked in plans/transfer.md. No checkpoint required."""
from collections import Counter
from fractions import Fraction as Q
import json
from math import comb
from pathlib import Path

import numpy as np
import policy as p


KINDS = ("common", "quartz", "wiki", "program")
CUTS = dict(head=25, attention=40, suffix=25)
MODELS = {"70": 6, "160": 12}
CAPS = {"head": (96007452222733110, 31), "attention": (1123745779787308905, 60),
        "suffix": (96007452222733110, 31)}
RISK = sum(Q(n, comb(64, 32)*(radius-CUTS[k])) for k, (n, radius) in CAPS.items())
assert RISK < Q(1, 20)


def keys(n=4):
    return [kind+str(j) for j in range(n) for kind in KINDS]


def labels(depth):
    assert depth in (6, 12)
    return ("head", "embedding", "final")+tuple(
        f"{name}{i}" for i in range(depth) for name in ("attn", "mlp"))


def indices(depth):
    return {"head": [0], "attention": [0, 3+2*(depth-2), 3+2*(depth-1)],
            "suffix": [0, 2, *range(3+2*(2*depth//3), 3+2*depth)]}


def decide(ref, alternatives, sample, mode):
    assert mode in ("adaptive", "pilot")
    pairs = {}
    for method, bound in (CUTS if mode == "adaptive" else {"attention": 48}).items():
        t = p.inversions(p.order(ref, sample), p.order(alternatives[method], sample))
        pairs[method] = t
        if t <= bound:
            return method, pairs
    return "full", pairs


def evaluate(g, draw, q):
    depth = (len(g)-3)//2
    groups = indices(depth)
    full = g.sum(0)
    f = p.score(full, q)
    b = p.order(f)
    n = 4 if q == "average" else 1
    energy = g[:, 64:64+n, 64:64+n].mean(axis=(1, 2))
    data = {"full_order": b, "query_share": (energy/energy.sum()).tolist(),
            "full_ties": 64-len(set(f))}
    alternatives = {}
    for name, where in groups.items():
        u = g[where].sum(0)
        h = p.score(u, q)
        a = p.order(h)
        actual = p.compare(a, b, full)
        w = p.vector(a)
        visible = float(w @ u[:64, :64] @ w)
        data[name] = dict(targets=actual, order=a, visible_sq=visible, ties=64-len(set(h)),
                          query_share=float(energy[where].sum()/energy.sum()),
                          decision=p.decision(h, f, draw, actual, visible > 0))
        alternatives[name] = h
    sample = draw["kendall"][:32]
    method, pairs = decide(f, alternatives, sample, "adaptive")
    approved = method != "full"
    data["adaptive"] = dict(method=method, approved=approved, pairs=pairs, full=32 if approved else 64,
                            wrong=approved and not data[method]["decision"]["kendall"]["good"],
                            eligible=[k for k in CUTS if data[k]["decision"]["kendall"]["good"]])
    return data


def summarize(rows):
    counts = {k: p.summary([r[k] for r in rows]) for k in CUTS}
    for method in CUTS:
        seq = [z[method]["query_share"] for z in rows]
        counts[method]["query_share"] = [min(seq), float(np.mean(seq)), max(seq)]
    samples = [z["adaptive"] for z in rows]
    counts["adaptive"] = dict(n=len(rows), count=dict(Counter(z["method"] for z in samples)),
        wrong=sum(x["wrong"] for x in samples), full=sum(z["full"] for z in samples),
        any_good=sum(bool(z["eligible"]) for z in samples),
        good_available_fallback=sum(bool(z["eligible"]) and not z["approved"] for z in samples),
        none_good_fallback=sum(not z["eligible"] and not z["approved"] for z in samples))
    return counts
