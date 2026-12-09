"""Independently compare the repaired ordinary caps and dense FP32 completion."""
from pathlib import Path
from fractions import Fraction as F
import json, hashlib, math, sys
import numpy as np
import dense_support as ds
from independent_checks import exp_interval

p = Path(__file__).parent
with np.load(sys.argv[1]) as archive:
    ku,vu,qu = archive["k"][:,0],archive["v"][:,0],archive["q"]
for off in (0,383):
    report=json.loads((p/f"corrected-{off}.json").read_bytes())
    original=json.loads((p/f"replay-{off}.json").read_bytes())
    extra=json.loads((p/"independent.json").read_bytes())[int(off!=0)]
    n=report["n"]; k,q,v=ds.bf(ku[:n]),ds.bf(qu[off,:4]),ds.bf(vu[:n])
    K,Q=ds.min_bf_scale(ku),ds.min_bf_scale(qu[off,:4])
    ki,qi=(k*K).astype(np.int64),(q*Q).astype(np.int64)
    assert 2*128*int(np.abs(ki).max())*int(np.abs(qi).max()) < 2**63
    raw=qi@ki.T; e=-((K*Q).bit_length()-1)
    wl,wu=exp_interval(raw-raw.max(1)[:,None],e)
    # An independent binary64 ordering proposes the 512 actual dense words.
    score=np.ldexp(raw.astype(np.float64),e)/math.sqrt(128)
    mass=np.exp(score-score.max(1,keepdims=True))
    x=((mass@v)/mass.sum(1)[:,None]).astype("<f4")
    shift=max(ds.grid_for((x,)),ds.min_bf_scale(vu))
    V=(v*shift).astype(np.int64); X=(x.astype(float)*shift).astype(np.int64)
    assert np.array_equal(v,V/shift) and np.array_equal(x,X/shift)
    L=np.floor(np.ldexp(wl,61)).astype(np.int64)
    U=np.ceil(np.ldexp(wu,61)).astype(np.int64)
    Dl,Du,N,E=ds.dense_moments(V,L,U)
    bounds=[]
    for h in range(4):
        err=(np.abs(N[h]-Dl[h]*X[h].astype(object))+
             (Du[h]-Dl[h])*np.abs(V-X[h]).max(0).astype(object))
        bounds.append(F(sum(err*err),Dl[h]*int(E[h])))
    hashes=set(); lowered=issued=0
    for name,profile in report["profile"].items():
        for new,old in zip(profile["arms"],original["profile"][name]["arms"]):
            assert new["mass_cap"]==old["mass_cap"] and new["stops"]==old["stops"] and new["unavailable"]==old["unavailable"]
            assert max(new["ordinary_unopened_fraction_upper"])>=extra["profile"][name]["max_ordinary_fraction_cap"][str(new["multiplier"])]
            if old["unavailable"]:
                c=new["dense_completion"];hashes.add(c["output_FP32_sha256"])
                assert c["total_K_B"]==old["completion_K_B_including_acquired"] and c["total_V_B"]==n*256 and c["norm_B"]==128
                assert all(b<=F(u)**2 for b,u in zip(bounds,c["directed_RMS_bounds"]))
            else:
                issued+=1
                assert all(new[k]==old[k] for k in ("output_FP32_sha256","V_B","norm_B"))
                for a,b in zip(new["checks"],old["checks"]):
                    xlow,ylow=a.pop("allowed_ordinary_mass_lower"),b.pop("allowed_ordinary_mass_lower")
                    assert a==b and xlow <= ylow
                    lowered+=xlow<ylow
    assert hashes=={hashlib.sha256(x.tobytes()).hexdigest()}
    print(off,"sparse groups",issued,"downward changes",lowered,"dense upper RMS",max(math.sqrt(r) for r in bounds))
