"""Pure decision logic from small Gram matrices. No model or private text required."""
from fractions import Fraction
import gzip
import json
from math import comb, sqrt
from pathlib import Path
import numpy as np

CORPORA = ("easy", "challenge", "openbook", "hellaswag")
LOSSES = ("letter", "text")
QUERIES = ("single", "average")
METHODS = ("full", "head", "kendall", "recall", "direction")
BUDGET = dict(kendall=32, recall=31, exact=62, direction=62, thinned=32)
SPLITS = dict(recall=(9, 22), exact=(16, 46), direction=(16, 46), thinned=(16, 16))
TARGET = dict(kendall="tau", recall="overlap", exact="perfect", direction="cos", thinned="cos")
GROUPS = ("head", "embedding", "final") + tuple(
    branch+str(i) for i in range(6) for branch in ("attn", "mlp"))


def tasks(count=8):
    return [(kind+str(i), loss) for i in range(count) for kind in CORPORA for loss in LOSSES]


def read(path):
    rec = json.loads(gzip.decompress(Path(path).read_bytes()))
    assert tuple(rec["groups"]) == GROUPS
    n = len(rec["ids"])
    ix = np.triu_indices(n)
    x = np.empty((len(GROUPS), n, n))
    x[:, *ix] = x[:, ix[1], ix[0]] = rec["grams"]
    assert np.isfinite(x).all()
    return rec, x


def order(scores, ids=range(64)):
    return sorted(ids, key=lambda i: (-scores[i], i))


def inversions(a, b):
    assert set(a) == set(b) and len(set(a)) == len(b)
    ranks = {i: j for j, i in enumerate(b)}
    seen = out = 0
    for j in a:
        r = ranks[j]
        out += (seen >> r).bit_count()
        seen |= 1 << r
    return out


def score(g, q):
    assert q in QUERIES
    n = 1 if q == "single" else 4
    diag = g.diagonal()[:64]
    q2 = g[64:64+n, 64:64+n].mean()
    assert np.min(diag) > 0 and q2 > 0
    z = g[:64, 64:64+n].mean(axis=1) / np.sqrt(diag*q2)
    assert np.isfinite(z).all()
    return z


def vector(a, centered=True):
    w = np.zeros(64)
    w[a[:16]] = 1.0
    if centered:
        w -= 0.25
    return w


def cosine(g, x, y):
    a, b = x @ g, y @ g
    x2, y2 = a @ x, b @ y
    if min(x2, y2) <= 0:
        return None
    return float(np.clip((a @ y)/sqrt(x2*y2), -1, 1))


def compare(a, b, g):
    x, y = vector(a), vector(b)
    g = g[:64, :64]
    m = inversions(a, b)
    h = len(set(a[:16]).intersection(b[:16]))
    return dict(m=m, tau=1-m/1008, overlap=h, perfect=(h == 16),
                cos=cosine(g, x, y), raw=cosine(g, x+0.25, y+0.25))


def probes(name, draw, head):
    if name == "kendall":
        return draw["kendall"][:32]
    s, t = SPLITS[name]
    w = draw["exact" if name == "direction" else name]
    ins = set(head[:16])
    return [i for i in w if i in ins][:s]+[i for i in w if i not in ins][:t]


def gate(name, sample, f, h, draw, visible):
    f = order(f, sample)
    if name == "kendall":
        return inversions(f, order(h, sample)) <= 48
    s = SPLITS[name][0]
    if set(f[:s]) != set(sample[:s]):
        return False
    if name == "thinned" and draw["coin"] >= 3:
        return False
    return bool(visible) if name in ("direction", "thinned") else True


def good(name, actual):
    if name == "kendall":
        return actual["m"] <= 504
    if name == "recall":
        return actual["overlap"] >= 12
    if name == "exact":
        return actual["perfect"]
    assert name in ("direction", "thinned")
    return actual["cos"] is not None and actual["cos"] >= .8


def clean_count(head, full, s, t):
    # Partition by the last sampled insider in the full order.
    ins = set(head[:16])
    before = count = 0
    for j, i in enumerate(full):
        if i in ins:
            count += comb(before, s-1)*comb(48-j+before, t)
            before += 1
    return Fraction(count, comb(16, s)*comb(48, t))


def decision(h, f, draw, actual, visible):
    orders = order(h), order(f)
    result = {}
    for name, b in BUDGET.items():
        j = probes(name, draw, orders[0])
        assert len(j) == b and len(set(j)) == b
        approved = gate(name, j, f, h, draw, visible)
        ok = good(name, actual)
        result[name] = dict(approved=approved, good=ok, wrong=approved and not ok,
                            full=b if approved else 64, sample=j)
        if name in SPLITS:
            prob = clean_count(*orders, *SPLITS[name])
            if name == "thinned":
                prob *= Fraction(3, 40)
            if name in ("thinned", "direction") and not visible:
                prob = Fraction(0)
            if not ok:
                assert prob <= Fraction(1, 20)
            result[name]["probability"] = str(prob)
    return result


def one(grams, q, draw):
    all_g = grams.sum(0)
    h, f = score(grams[0], q), score(all_g, q)
    a, b = order(h), order(f)
    p = vector(a)
    n = float(p @ grams[0, :64, :64] @ p)
    obs = compare(a, b, all_g)
    return dict(targets=obs, head_order=a, full_order=b, visible_sq=n,
                head_ties=64-len(set(h)), full_ties=64-len(set(f)),
                decision=decision(h, f, draw, obs, n > 0))


def summary(rows):
    z = [x["targets"] for x in rows]
    out = {"n": len(rows)}
    for key in ("tau", "overlap", "cos", "raw"):
        seq = [a[key] for a in z if a[key] is not None]
        out[key] = [min(seq), float(np.mean(seq)), max(seq)] if seq else []
    for k in BUDGET:
        d = [a["decision"][k] for a in rows]
        approvals = sum(e["approved"] for e in d)
        out[k] = dict(good=sum(e["good"] for e in d), approved=approvals,
                      wrong=sum(e["wrong"] for e in d), fallback=len(rows)-approvals,
                      full=sum(e["full"] for e in d))
        if k in SPLITS:
            out[k]["expected_approved"] = float(sum(Fraction(e["probability"]) for e in d))
            out[k]["expected_wrong"] = float(sum(Fraction(e["probability"]) for e in d if not e["good"]))
    return out
