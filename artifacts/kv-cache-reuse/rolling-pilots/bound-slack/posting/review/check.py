"""Independent mathematical and fixed-capture checks of the ordered-index packet."""
from decimal import Decimal, ROUND_CEILING, localcontext
from hashlib import sha256
from pathlib import Path
import gzip
import json
import numpy as np
import sys


W = Path.cwd()
packet, trace = map(Path, sys.argv[1:3])
sys.path.insert(0, str(W / "artifacts/kv-cache-reuse/rolling-generalization/index"))
import replay_index as archive


def dyadic(n):
    lo = 0
    for e in reversed(range(n.bit_length())):
        if (n >> e) & 1:
            yield lo, 1 << e
            lo += 1 << e


def decode(x):
    x = (x.astype("<u4") << 16).view("<f4").astype(np.float64)
    assert np.isfinite(x).all()
    ab = np.abs(x[x != 0])
    assert ab.min() >= 2.0 ** -126
    exp = int(np.frexp(ab.min())[1]) - 8
    integer = np.ldexp(x, -exp)
    assert np.abs(integer).max() < 2**53
    integer = integer.astype("int64")
    assert (np.ldexp(integer.astype(float), exp) == x).all()
    return integer, exp


def exact_raw_cost_small(k, q, tau, logmark, prices):
    def walk(a, b):
        w = b - a
        kk, uu = k[a:b], logmark[a:b]
        full = w
        for mask in range(1, 2**w):
            keep = np.array([(mask >> j) & 1 for j in range(w)], dtype=bool)
            rem = w - int(keep.sum())
            if rem >= full:
                continue
            ok = all(((kk[keep] * h).max(0).sum() <= t + uu[keep].min())
                     for h, t in zip(q, tau))
            if ok:
                full = rem
        opt = np.minimum(w * 256, prices + full * 256)
        xr = np.stack([np.sort(kk * h, axis=0)[::-1].sum(1) for h in q])
        thresh = tau[:, None] + np.sort(uu)
        raw = int((xr > thresh).sum(1).max())
        if w > 1:
            lcost, lb, lf = walk(a, (a+b)//2)
            rcost, rb, rf = walk((a+b)//2, b)
            raw = max(raw, lf + rf)
            opt = np.minimum(opt, lcost + rcost)
        floor = np.minimum(w * 256, prices + raw*256)
        if w > 1:
            floor = np.minimum(floor, lb+rb)
        assert raw <= full and np.all(floor <= opt)
        return opt, floor, raw
    return walk(0, len(k))


def logs(x, exp):
    # Another upper bound, taking the ceiling after 75-decimal evaluation
    # and moving up one lattice unit. Ranks on the capture should survive.
    with localcontext() as c:
        c.prec = 75
        unit = Decimal(128).sqrt() * (Decimal(2)**(-exp))
        def f(v):
            if v == 1:
                return 0
            return int((Decimal.from_float(float(v)).ln()*unit)
                       .to_integral_value(rounding=ROUND_CEILING)) + 1
        return np.fromiter(map(f, x), dtype=np.int64, count=len(x))


def check_posts(k, q, cutoff, row, tag):
    answers = []
    for a, m in dyadic(len(k)):
        best_raw, best_both = 0, 0
        for h, T in zip(q, cutoff):
            prof = np.sort(k[a:a+m] * h, axis=0)[::-1]
            # With r revealed, each remaining maximum exceeds this quantile.
            b = prof.sum(1)
            raw = int(np.sum(b > T))
            post = 0
            for e in range(8, 49, 2):
                t = 2**e
                if t*(m-1) + np.max(abs(prof)).item() > 2**63-1:
                    continue
                v = np.min(prof + (np.arange(m) * t)[:, None], axis=0)
                delta = sum(x.item() for x in v) - int(T)
                post = max(post, (delta + t-1) // t)
            best_raw = max(best_raw, raw)
            best_both = max(best_both, min(256*m,256*raw+4*post))
        answers.append((best_raw, best_both))
    assert sum(x for x,y in answers) == row[tag+"_raw_floor"]
    assert sum(y for x,y in answers)+256*row["tail"] == row[tag+"_B_floor"]


def check_actual_tree(k, q, cutoff, orderlog, receipt, prices):
    m = len(k)
    raw0 = costs0 = None
    totals = np.zeros(len(prices), dtype=np.int64)
    for e in range(m.bit_length()):
        w = 1<<e
        b = m//w
        local = k[:b*w].reshape(b,w,k.shape[1])
        marks = np.sort(orderlog[:b*w].reshape(b,w), axis=1)
        sign_sorts = np.sort(local, axis=1)
        raw = np.zeros(b, dtype=np.int64)
        for h,T in zip(q, cutoff):
            high = np.where(h<0,sign_sorts*h,sign_sorts[:,::-1]*h)
            raw = np.maximum(raw, np.sum(high.sum(2) > T+marks, axis=1))
        if raw0 is not None:
            raw = np.maximum(raw,raw0[:2*b:2]+raw0[1:2*b:2])
        costs = np.minimum(256*w, raw[:,None]*256+prices)
        if costs0 is not None:
            costs = np.minimum(costs,costs0[:2*b:2]+costs0[1:2*b:2])
        if (m>>e)&1:
            totals += costs[-1]
        raw0, costs0 = raw, costs
    want = np.array([receipt["actual"]["totals_B"][str(p)] for p in prices])
    assert (totals == want).all()
    return (totals + receipt["tail_B"]).tolist()


def check_pairs(k, q, piv, marks, taus, exp, evidence):
    from mpmath import mp
    mp.dps = 90
    unit = (mp.mpf(2)**exp)/mp.sqrt(128)
    for sample in evidence["pairs"]["examples"]:
        i,j = sample["rows"]
        left,right = k[i].copy(), k[j].copy()
        ix = sample["coords"]
        left[ix],right[ix] = right[ix].copy(),left[ix].copy()
        for h in range(4):
            for s, pos in enumerate((i,j)):
                dot = int(q[h]@k[pos])
                cut = mp.log(mp.mpf(float(marks[pos]))*mp.mpf(float(taus[h])))
                assert (dot-int(piv[h]))*unit < cut
                changed = int(q[h]@(left,right)[s])
                assert changed == sample["raw_alternative"][h][s]
                assert changed <= piv[h]
                if (s,h)==(sample["target_side"],sample["target_head"]):
                    assert (changed-int(piv[h]))*unit > cut


def main():
    prices = np.array([0,128,256,512])
    gen = np.random.default_rng(173)
    for _ in range(32):
        k = gen.integers(-6,7,(8,3)); q = gen.integers(-6,7,(2,3))
        for absmark, T in [(0,0),(0,-8),(9,-8)]:
            marks = -gen.integers(0,absmark+1,8)
            cutoff = (q@k.T).max(1)+T
            exact_raw_cost_small(k,q,cutoff,marks,prices)
    refrows = json.loads(gzip.decompress((W/"artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz").read_bytes()))["rows"]
    posts = json.loads((packet/"posts.json").read_text())["rows"]
    pairs = json.loads((packet/"pairs.json").read_text())["rows"]
    tree = json.loads((packet/"tree.json").read_text())
    with np.load(trace) as ar:
        k, ek = decode(ar["k"][:,0])
        queries, eq = decode(ar["q"][[0,-1],:4])
    assert ek+eq == -41
    maxbound = int(np.max(abs(k))) * int(np.max(abs(queries))) * 128 * 4
    assert maxbound < 2**63
    print("96 exhaustive 8-row problems, exponent scales",ek,eq,"fourfold int64 bound",maxbound)
    for q, p, t, z, ref in zip(queries, posts, tree, pairs, refrows):
        m = p["pool"]; n = m+p["tail"]; taus = np.array(p["tau"])
        piv = (q@k[:n].T).max(1)
        assert piv.tolist() == p["pivot_integer"]
        cut = piv + logs(taus,ek+eq)
        # Threshold construction differs from the submitted implementation by <=2 units.
        assert np.max(abs(cut - np.array(p["cut_integer_upper"]))) <= 2
        ident = tuple(ref[f] for f in ("model","workload","nominal","layer","group","position"))
        marks = archive.ClockForest(list(dyadic(m)),archive.seed_for(ident,0)).complete(m)
        assert sha256(marks.astype("<f8").tobytes()).hexdigest() == ref["replicas"][0]["shared_mark_sha256"]
        check_posts(k[:m],q,piv,p,"pivot")
        check_posts(k[:m],q,cut,p,"terminal")
        spent = check_actual_tree(k[:m],q,cut,logs(marks,ek+eq),t,prices)
        check_pairs(k,q,piv,marks,taus,ek+eq,z)
        print("offset",p["offset"],"actual tree with tail",spent,"post/pivot/pair OK",flush=True)


if __name__ == "__main__":
    main()
