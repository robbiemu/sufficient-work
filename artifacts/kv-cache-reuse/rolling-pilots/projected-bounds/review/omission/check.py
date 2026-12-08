"""Independently check the contiguous rank and PPS receipts on the original words."""
import argparse
from fractions import Fraction as F
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import dense_support as ds


def exact_sum(word):
    total = 0
    for x in word:
        numerator, denominator = float(x).as_integer_ratio()
        total += numerator << (1075 - denominator.bit_length())
    return F(total, 1 << 1074)


def exp_interval(raw, exponent):
    raw = np.ascontiguousarray(raw)
    low, high = np.empty_like(raw, dtype=float), np.empty_like(raw, dtype=float)
    ds.lib.weights(raw, raw.size, exponent, 128, low, high)
    return low, high


def dyadic_limit(n, hits, value):
    den = 2**20
    j = int(F(value)*den)
    assert F(j, den) == F(value)
    def cdf_numerator(num):
        return sum(math.comb(n, i) * num**i * (den-num)**(n-i) for i in range(hits+1))
    assert 400*cdf_numerator(j) <= den**n < 400*cdf_numerator(j-1)


def get_mask(entry, wl, wu):
    m, cap, off, pwr = (entry[k] for k in ("m", "cap", "offset", "power"))
    high = (wl[:, :m] >= cap).any(0)
    assert np.array_equal(high, (wu[:, :m] >= cap).any(0))
    omitted = np.flatnonzero(~high)
    assert int(high.sum()) == entry["high_count"]
    n = entry["ns"]
    rng = np.random.Generator(np.random.Philox([0xBE4A9137, off, pwr, n]))
    draws = omitted[rng.integers(len(omitted), size=n)]
    clocks = rng.integers(0, 2**32, size=n, dtype=np.uint64).astype(float) * 2**-32
    audits = np.unique(draws)
    assert len(audits) == entry["unique_audit"]
    got = clocks*cap <= wl[:, draws]
    assert np.array_equal(got, clocks*cap <= wu[:, draws])
    assert got.sum(1).tolist() == entry["counts"]
    mask = high.copy()
    mask[audits] = True
    for h, (x, u, b) in enumerate(zip(entry["counts"],entry["limit"],entry["B"],strict=True)):
        dyadic_limit(n,x,u)
        old = F(u)*len(omitted)*F(cap)
        assert float(old) == entry["audit_B_before_subtraction"][h]
        assert F(b) >= max(F(0), old - exact_sum(wl[h,audits]))
        true_upper = exact_sum(wu[h,:m][~mask])
        assert true_upper <= F(entry["actual_unopened_mass_upper_for_validation"][h]) <= F(b)
    assert mask.sum() == entry["state"]["retained_pool_rows"]
    assert (int(mask.sum()) + entry["n"]-m)*256 == entry["state"]["paid_K_B"]
    return mask


def rank_mask(m, nominal, wl, wu, row):
    count = row["sealed_rows_read"]
    dlo = np.array([np.nextafter(float(exact_sum(r)), -np.inf) for r in wl])
    dhi = np.array([np.nextafter(float(exact_sum(r)), np.inf) for r in wu])
    plo = np.nextafter(wl[:,:m]/dhi[:,None], -np.inf).max(0)
    phi = np.nextafter(wu[:,:m]/dlo[:,None], np.inf).max(0)
    priority = (nominal[:,:m]/nominal.sum(1, keepdims=True)).max(0)
    order = np.argsort(-priority, kind="stable")
    mask = np.zeros(m, dtype=bool)
    mask[order[:count]] = True
    assert min(plo[mask]) > max(phi[~mask])
    for h in range(4):
        u = exact_sum(wu[h,:m][~mask])
        assert u/F(dlo[h]) <= F(1,100)
        assert u <= F(row["exact_cut_mass_cap"][h]) <= F(row["root_subtracted_cap"][h]) < 1
    mask[order[count-1]] = False
    assert any(exact_sum(wl[h,:m][~mask])/F(dhi[h]) > F(1,100) for h in range(4))
    mask[order[count-1]] = True
    return mask


def energy_witness(vraw, vals, wl, wu):
    unit = ds.min_bf_scale(vraw)
    vi = (vals*unit).astype(np.int64)
    assert np.array_equal(vi/unit, vals)
    low = np.floor(np.ldexp(wl,60)).astype(np.int64)
    high = np.ceil(np.ldexp(wu,60)).astype(np.int64)
    dl,du,num,energy = ds.dense_moments(vi, low, high)
    vmin,vmax = vi.min(0).astype(object),vi.max(0).astype(object)
    max_energy = sum(np.maximum(abs(vmin),abs(vmax))**2)
    return unit,dl,du,num,energy,vmin,vmax,max_energy


def verified_rms_enclosure(x, h, witness):
    unit,dl,du,num,energy,vmin,vmax,max_energy = witness
    xunit = ds.grid_for([x.astype(float)])
    xi = (x.astype(float)*xunit).astype(np.int64).astype(object)
    assert np.array_equal(xi/xunit, x.astype(float))
    estimate = abs(num[h]*xunit - dl[h]*xi*unit)
    remainder = (du[h]-dl[h])*np.maximum(abs(vmin*xunit-xi*unit),abs(vmax*xunit-xi*unit))
    energy_hi = int(energy[h]) + (du[h]-dl[h])*max_energy
    lo2 = F(sum(np.maximum(estimate-remainder, 0)**2), du[h]*energy_hi*xunit**2)
    hi2 = F(sum((estimate+remainder)**2), dl[h]*int(energy[h])*xunit**2)
    assert hi2 <= F(1,400)
    scale = 10**10
    floor_root = lambda f: math.isqrt((f.numerator*scale**2)//f.denominator)
    return [floor_root(lo2),floor_root(hi2)+1]


def digest(a):
    return hashlib.sha256(a.astype("<f4").tobytes()).hexdigest()


def moment_sweep(shifted, mask, published):
    # The upper support, mean and population variance here all come from
    # the omitted data. These approximate arithmetic ratios are diagnostics.
    errors = []
    for width, table in published.items():
        w = int(width)
        for head,scores in enumerate(shifted):
            actual = math.fsum(np.exp(scores[~mask]))
            sums = {g: [] for g in table}
            for i in range(0,len(mask),w):
                xx = scores[i:i+w][~mask[i:i+w]]
                if not xx.size:
                    continue
                mu = math.fsum(xx)/len(xx)
                var = math.fsum((float(x)-mu)**2 for x in xx)/len(xx)
                mx = max(xx)
                for g,terms in sums.items():
                    b = mx+float(g)
                    d = b-mu
                    value = math.exp(mu) if var==0 else (
                        var*math.exp(b) + d*d*math.exp(mu-var/d))/(var+d*d)
                    terms.append(len(xx)*value)
            for g,terms in sums.items():
                check = math.fsum(terms)/actual
                ref = table[g][head]
                assert check >= 1-1e-12 and math.isclose(check,ref,rel_tol=1e-10)
                errors.append(abs(check/ref-1))
    return dict(ratios_checked=len(errors),maximum_relative_disagreement=max(errors))


def replay_words(mask, facts, wl, wu, mass, vals, tape, witness, group_hash=None):
    m = len(mask)
    union = np.zeros(m,dtype=bool)
    words, result = [], []
    for h,row in enumerate(facts):
        j = row["level"]
        tau = 2.**(-j/4)
        tl=th=tau
        while F(tl)**4 > F(1,2**j):
            tl = math.nextafter(tl, -math.inf)
        while F(th)**4 < F(1,2**j):
            th = math.nextafter(th, math.inf)
        possible = wu[h,:m] >= np.nextafter(tl*np.nextafter(tape, -np.inf), -np.inf)
        certain = wl[h,:m] >= np.nextafter(th*np.nextafter(tape, np.inf), np.inf)
        hot = wl[h,:m] >= th
        assert np.array_equal(possible, certain) and np.array_equal(hot, wu[h,:m]>=tl)
        miss = certain & ~mask
        assert int(miss.sum()) == row["count"] <= row["count_upper"]
        assert int((miss & hot).sum()) == row["heavy"]
        lights = int((miss & ~hot).sum())
        htlo = exact_sum(wl[h,:m][miss & hot]) + lights*F(tl)
        hthi = exact_sum(wu[h,:m][miss & hot]) + lights*F(th)
        assert hthi <= F(row["HT_upper"])
        assert float(htlo)-1e-13 <= row["HT"] <= float(hthi)+1e-13
        wh = mass[h,:m][hot & mask]
        hv = vals[:m][hot & mask]
        lv = vals[:m][certain & mask & ~hot]
        tail_weight = mass[h,m:]
        y = ((tail_weight@vals[m:] + wh@hv + tau*lv.sum(0)) /
             (tail_weight.sum() + wh.sum() + tau*len(lv))).astype("<f4")
        if "hash" in row:
            assert digest(y) == row["hash"]
        words.append(y)
        bounds = verified_rms_enclosure(y,h,witness)
        assert bounds[0] <= row["error"]*1.e10 <= bounds[1]
        result.append(dict(head=h,stop=j,miss=int(miss.sum()),heavy=int((miss & hot).sum()),
                           ht_enclosure=[float(htlo),float(hthi)],rms_in_1e_minus_10=bounds))
        union |= certain & mask
    if group_hash is not None:
        assert digest(np.stack(words)) == group_hash
    return 256*(int(union.sum())+len(vals)-m), result


def audit(args):
    root = args.repo/"artifacts/kv-cache-reuse"
    archive_hash = hashlib.sha256(args.archive.read_bytes()).hexdigest()
    assert archive_hash == "539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495"
    with gzip.open(root/"rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz") as st:
        ledger = json.load(st)["rows"]
    comparator = json.loads((root/"rolling-pilots/split-prefix/paid.json").read_bytes())["replays"]
    aggregate = json.loads(args.aggregate.read_bytes())["results"]
    with np.load(args.archive,allow_pickle=False) as z:
        ku,vu,qu = z["k"][:,0],z["v"][:,0],z["q"]
    data = []
    for line,comp,ag in zip(ledger,comparator,aggregate,strict=True):
        off,m,n = (line[k] for k in ("offset","m","n"))
        assert off == ag["offset"] and m == ag["pool"] and n == ag["n"]
        assert (comp["paid_K_B"],comp["common_V_B"]) == (ag["split_K_B"],ag["split_V_B"])
        keys,queries,vals = ds.bf(ku[:n]),ds.bf(qu[off,:4]),ds.bf(vu[:n])
        kscale,qscale = ds.min_bf_scale(ku[:n]),ds.min_bf_scale(qu[off,:4])
        ki,qi = (keys*kscale).astype(np.int64),(queries*qscale).astype(np.int64)
        assert np.array_equal(ki/kscale,keys) and np.array_equal(qi/qscale,queries)
        assert 2*128*int(abs(ki).max())*int(abs(qi).max()) < 2**63
        dots = qi@ki.T
        best = dots.max(1,keepdims=True)
        assert np.array_equal(best[:,0],dots[:,np.r_[0,m:n]].max(1))
        e = -((qscale*kscale).bit_length()-1)
        wl,wu = exp_interval(dots-best,e)
        scores = np.ldexp(dots.astype(float),e)/math.sqrt(128)
        nominal = np.exp(scores-scores.max(1,keepdims=True))
        witness = energy_witness(vu[:n],vals,wl,wu)
        tape = ds.mark_tape(line)
        eps = dict(offset=off,split_K_B=comp["paid_K_B"],split_V_B=comp["common_V_B"],cases={})
        for entry in json.loads((args.pps/f"audit-{off}.json").read_bytes()):
            pwr = entry["power"]
            mask = get_mask(entry,wl,wu)
            state = entry["state"]
            assert state["pivot"] == dots.argmax(1).tolist() == entry["witness"]
            arm = state["arms"][0]
            if arm["unavailable"]:
                assert pwr == 16 and len([j for j in arm["stops"] if j is None]) == 1
                dense = ((nominal@vals)/nominal.sum(1,keepdims=True)).astype("<f4")
                replacement = arm["dense_completion"]
                assert digest(dense) == replacement["output_FP32_sha256"]
                assert replacement["total_K_B"] == replacement["total_V_B"] == n*256
                assert replacement["norm_B"] == 128
                bounds=[verified_rms_enclosure(dense[h],h,witness) for h in range(4)]
                eps["cases"][str(pwr)] = dict(fallback=True,per_K_or_V_B=n*256,
                                                rms_in_1e_minus_10=bounds)
            else:
                facts = [dict(level=j,count=c["actual_missed_count"],heavy=c["actual_missed_heavy"],
                              HT=c["actual_omitted_HT"],count_upper=c["count_upper"],HT_upper=c["HT_upper"],
                              error=c["actual_FP32_original_RMS"])
                         for j,c in zip(arm["stops"],arm["checks"],strict=True)]
                vb, rr = replay_words(mask,facts,wl,wu,nominal,vals,tape,witness,arm["output_FP32_sha256"])
                assert vb == arm["V_B"] and arm["norm_B"] == 128
                kb=state["paid_K_B"]
                eps["cases"][str(pwr)] = dict(K_B=kb,V_B=vb,high_rows=entry["high_count"],
                    distinct_audits=entry["unique_audit"],heads=rr,production_room_B=comp["paid_K_B"]+comp["common_V_B"]-kb-vb)
        case=next(c for c in ag["cases"] if c["width"]==1 and c["target"]==.01)
        mask=rank_mask(m,nominal,wl,wu,case)
        facts=[dict(level=r["stop"],count=r["missed_count"],heavy=r["missed_heavy"],
                    HT=r["missed_HT"],count_upper=r["omission"]["count_upper"],
                    HT_upper=r["omission"]["HT_upper"],error=r["actual_FP32_original_RMS"],
                    hash=r["FP32_words_sha256"]) for r in case["head_checks"].values()]
        vb,rr = replay_words(mask, facts, wl, wu, nominal, vals, tape, witness)
        kb = (int(mask.sum())+n-m)*256
        assert (kb,vb,case["aggregate_root_table_B"]) == (case["key_raw_B"],case["exact_V_B"],128)
        eps["cases"]["rank"] = dict(K_B=kb,V_B=vb,root_record_B=128,heads=rr,
            all_in_baseline_room_B=comp["paid_K_B"]+comp["common_V_B"]-kb-vb-128,
            moment_diagnostic=moment_sweep(np.ldexp((dots[:,:m]-best).astype(float),e)/math.sqrt(128),
                                          mask,case["moment_oracle_mass_ratios"]))
        data.append(eps)
        print(off, "original words, exact mass intervals, native budgets checked", flush=True)
    return data


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for f in ("repo","archive","pps","aggregate","out"):
        p.add_argument(f,type=Path)
    args=p.parse_args()
    assert __debug__
    result=audit(args)
    with args.out.open("x") as st:
        json.dump(result,st,indent=2)
        st.write("\n")
