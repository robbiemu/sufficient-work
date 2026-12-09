"""Recompute masks, original numerics, tape, words, budgets, and bytes for the grant screen."""
from collections import Counter
from fractions import Fraction as F
import gzip
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
import dense_support as ds


root = Path.cwd()
here = Path(__file__).parent
pack = root / "artifacts/kv-cache-reuse/rolling-pilots"
sys.path.insert(0, str(pack / "progressive-prefix"))
import progressive_rows
import kv_cert_intervals

spec = importlib.util.spec_from_file_location("candidate", here / "candidate-pinned.py")
candidate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(candidate)
candidate.p, candidate.iv = progressive_rows, kv_cert_intervals
mp.mp.dps = 75


def exact_sum(values):
    # Every binary64 input is an integer in units of 2^-1074.
    acc = 0
    for x in values:
        n, d = float(x).as_integer_ratio()
        acc += n << (1075 - d.bit_length())
    return F(acc, 1 << 1074)


def exp_interval(raw, e):
    raw = np.ascontiguousarray(raw, dtype=np.int64)
    lo, hi = np.empty_like(raw, dtype=float), np.empty_like(raw, dtype=float)
    ds.lib.weights(raw,raw.size,e,128,lo,hi)
    return lo, hi


def real_grid(j):
    t = float(mp.power(2, -mp.mpf(j)/4))
    low = high = t
    while F(low)**4 > F(1,2**j):
        low = math.nextafter(low,-math.inf)
    while F(high)**4 < F(1,2**j):
        high = math.nextafter(high, math.inf)
    return low, high


def grant_order(table):
    totals = [exact_sum(row) for row in table]
    priority = [max(F(float(table[h,j])) / totals[h] for h in range(4)) for j in range(table.shape[1])]
    return sorted(range(table.shape[1]), key=lambda j: (-priority[j],j)), totals


def min_granted_cut(table, order, totals, tail, target):
    left = totals.copy()
    for i, region in enumerate(order):
        if all(x <= (s+t)*target for x,s,t in zip(left,totals,tail)):
            return i
        left = [x-F(float(table[h,region])) for h,x in enumerate(left)]
    return len(order)


def check_one(off, row, split, signed, kraw, vraw, qraw):
    test = json.loads((here / f"replay-{off}.json").read_text())
    m,n = row["m"],row["n"]
    assert (test["pool"],test["n"]) == (m,n)
    assert test["comparator_K_B"] == [split["paid_K_B"],signed["signed_K"]]
    assert split["common_V_B"] == (split["sampled_rows"]+n-m)*256
    ks, qs = ds.min_bf_scale(kraw), ds.min_bf_scale(qraw)
    k,q,v = ds.bf(kraw[:n]), ds.bf(qraw), ds.bf(vraw[:n])
    ki, qi = (k*ks).astype(np.int64), (q*qs).astype(np.int64)
    assert np.array_equal(ki/ks,k) and np.array_equal(qi/qs,q)
    assert 2*128*int(np.abs(ki).max())*int(np.abs(qi).max()) < 2**63
    raw = qi @ ki.T
    exponent = -((qs*ks).bit_length()-1)
    ul, uu = exp_interval(raw,exponent)
    wl, wu = exp_interval(raw-raw.max(1)[:,None],exponent)
    table = candidate.cap_table(q,kraw,m)
    assert table.nbytes == test["grant_table_B"]
    for h in range(4):
        assert all(exact_sum(block) <= F(float(cap)) for cap,block in zip(table[h],uu[h,:m].reshape(-1,16)))
    order, totals = grant_order(table)
    tail = [exact_sum(w[m:]) for w in ul]
    cuts={a: (b-table.nbytes-256*(n-m))//(16*256) for a,b in zip(("split_budget","signed_budget"),test["comparator_K_B"])}
    cuts["one_percent"] = min_granted_cut(table,order,totals,tail,F(1,100))
    cuts["one_tenth_percent"] = min_granted_cut(table,order,totals,tail,F(1,1000))
    assert [int(x) for x in cuts.values()] == [test["profile"][a]["retained_pool_rows"]//16 for a in cuts]
    tape = ds.mark_tape(row)
    assert float(np.linalg.norm(v[m:],axis=1).max()) < test["value_norm_bound"]
    nom_grid = np.exp2(-np.arange(161)/4)
    scores = np.ldexp(raw.astype(np.float64),exponent) / math.sqrt(128)
    nominal = np.exp(scores-scores.max(1,keepdims=True))
    den = nominal.sum(1)
    dense = (nominal @ v) / den[:,None]
    rms = np.sqrt((nominal @ np.einsum("ij,ij->i", v,v))/den)
    counts = Counter()
    out = {}
    for name,cut in cuts.items():
        prof = test["profile"][name]
        assert prof["pivot"] == raw.argmax(1).tolist()
        regions = np.zeros(m//16, dtype=bool)
        regions[order[:cut]] = True
        full = np.r_[np.repeat(regions,16),np.ones(n-m,dtype=bool)]
        pool = full[:m]
        assert all(full[i] for i in prof["pivot"])
        assert prof["paid_K_B"] == table.nbytes+256*int(full.sum())
        omitted = [exact_sum(row_[~full]) for row_ in wu]
        retained = [exact_sum(row_[full]) for row_ in wl]
        ref_ordinary = nominal[:,~full].sum(1)/den
        np.testing.assert_allclose(ref_ordinary,prof["actual_ordinary_omitted_fraction"],rtol=5e-12)
        endpoint_summary = {"retained_pool_rows":int(pool.sum()), "K_B":prof["paid_K_B"],"passing":[], "max_ordinary_fraction_cap":{}}
        for arm in prof["arms"]:
            f = arm["multiplier"]
            B = list(map(F,arm["mass_cap"]))
            assert all(b>=s for b,s in zip(B,omitted))
            fub = [b/(b+d) for b,d in zip(B,retained)]
            endpoint_summary["max_ordinary_fraction_cap"][f] = float(max(fub))
            bound = np.max(table[:,~regions],axis=1)*f
            pivot_l = ul[np.arange(4),raw.argmax(1)]
            assert (arm["unavailable"]=="pivot") == (not np.all(bound < pivot_l))
            if arm["unavailable"]:
                assert arm["completion_K_B_including_acquired"] == n*256+table.nbytes
                counts[arm["unavailable"]] += 1
                continue
            endpoint_summary["passing"].append(f)
            counts["issued_group"] += 1
            union = np.zeros(m,dtype=bool)
            words=[]
            for h,(j,chk) in enumerate(zip(arm["stops"],arm["checks"])):
                l,u = real_grid(j)
                possible = wu[h,:m] >= np.nextafter(l*np.nextafter(tape,-np.inf),-np.inf)
                certain = wl[h,:m] >= np.nextafter(u*np.nextafter(tape, np.inf),np.inf)
                assert np.array_equal(possible,certain)
                hot = wl[h,:m] >= u
                assert np.array_equal(hot,wu[h,:m] >= l)
                assert not np.any(hot & ~certain)
                miss = certain & ~pool
                assert int(miss.sum()) == chk["actual_missed_count"] <= chk["count_upper"]
                assert int((miss & hot).sum()) == chk["actual_missed_heavy"]
                counts["head"] += 1
                counts["nonempty_miss"] += int(miss.any())
                counts["heavy_miss"] += int((miss&hot).any())
                prior_ht_low = exact_sum(wl[h,:m][miss & hot])+F(l)*int((miss & ~hot).sum())
                prior_ht_high = exact_sum(wu[h,:m][miss & hot])+F(u)*int((miss & ~hot).sum())
                assert prior_ht_high <= F(chk["HT_upper"])
                assert abs(chk["actual_omitted_HT"]-float(prior_ht_low))/max(float(prior_ht_low),1) <= 1e-13
                retrieved = exact_sum(wl[h,:m][pool & hot])+F(l)*int((pool & certain & ~hot).sum())
                assert F(chk["missed_pool_fraction_upper"]) >= F(chk["HT_upper"])/(F(chk["HT_upper"])+retrieved) - F(1,10**12)
                truth_tau = mp.power(2,-mp.mpf(j)/4)
                tailcap = min((mp.mpf(float(B[h]))/truth_tau*mp.expm1(x)+mp.log(16100))/x for x in (mp.mpf(1)/16,mp.mpf(1)/8,mp.mpf(1)/4,mp.mpf(1)/2,1,2,4,8,16))
                assert chk["count_upper"]>=int(mp.floor(tailcap))
                assert mp.mpf(chk["HT_upper"])>=truth_tau*tailcap
                assert F(chk["allowed_ordinary_mass_lower"]) >= B[h]
                union |= pool & certain
                light = v[:m][pool & certain & ~hot]
                hv = v[:m][pool & hot]
                wh = nominal[h,:m][pool & hot]
                tw = nominal[h,m:]
                t = nom_grid[j]
                x = ((tw @ v[m:] + wh @ hv + t*light.sum(0)) /
                     (tw.sum() + wh.sum() + t*len(light))).astype("<f4")
                assert abs(float(np.linalg.norm(x-dense[h])/rms[h])-chk["actual_FP32_original_RMS"]) < 2e-10
                words.append(x)
            assert hashlib.sha256(np.stack(words).tobytes()).hexdigest()==arm["output_FP32_sha256"]
            assert arm["V_B"]==256*(int(union.sum())+n-m) and arm["norm_B"]==128
        out[name] = endpoint_summary
    return {"offset":off,"cells":table.size,"counts":dict(counts),"profile":out,
            "tail_norm_max":float(np.linalg.norm(v[m:],axis=1).max()),
            "dense_K_B":n*256,"fallback_K_B":n*256+table.nbytes}


if __name__=="__main__":
    with gzip.open(root / "artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz") as stream:
        rows=json.load(stream)["rows"]
    split=json.loads((pack/"split-prefix/paid.json").read_text())["replays"]
    signed={r["offset"]:r for r in json.loads((pack/"split-prefix/signed_actual_22.json").read_text())}
    with np.load(sys.argv[1]) as archive:
        kraw, vraw, qraw=archive["k"][:,0],archive["v"][:,0],archive["q"]
    out=[]
    for row,cmp in zip(rows,split):
        off=row["offset"]
        result=check_one(off,row,cmp,signed[off],kraw,vraw,qraw[off,:4])
        print(off,result["counts"],flush=True)
        out.append(result)
    (here/"independent.json").write_text(json.dumps(out,indent=2)+"\n")
