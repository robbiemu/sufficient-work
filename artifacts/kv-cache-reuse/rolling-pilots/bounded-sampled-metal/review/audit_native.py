"""Reproduce the native call and independently enclose its direct weighted residual."""
import argparse
from fractions import Fraction
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import sys

import numpy as np
import mlx.core as mx

from audit import bf16, digest, load, mmap_member


def upper_ratio(upper,d,e):
    target=Fraction(float(d))*Fraction(float(e))
    root=math.sqrt(float(target))
    while Fraction(root)**2>target:
        root=math.nextafter(root,0.)
    ratio=Fraction(float(upper))/Fraction(root)
    val=float(ratio)
    return math.nextafter(val,math.inf) if Fraction(val)<ratio else val


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("packet",type=Path)
    ap.add_argument("fixture",type=Path)
    ap.add_argument("repo",type=Path)
    ap.add_argument("destination",type=Path)
    a=ap.parse_args()
    sys.path.insert(0,str(a.repo/"scripts"))
    import kv_cert_intervals as iv
    sources={k:mmap_member(a.fixture,k) for k in ("q","k","v","query_positions")}
    comp=load(a.packet/"component.json")
    raw_deferred=load(a.packet/"deferred.json")
    with a.fixture.open("rb") as f:
        raw_sha=hashlib.file_digest(f,"sha256").hexdigest()
    assert raw_sha==load(a.packet/"pins.json")["fixture_sha256"]
    report={"fixture_sha256":raw_sha,"numpy":np.__version__,"mlx":importlib.metadata.version("mlx"),
            "device":mx.device_info()["device_name"],"cases":[]}
    for receipt,row in zip(comp,raw_deferred):
        off=receipt["offset"]
        n=int(sources["query_positions"][off])+1
        qbits=np.ascontiguousarray(sources["q"][off,:4])
        kbits=np.ascontiguousarray(sources["k"][:n,0])
        vbits=np.ascontiguousarray(sources["v"][:n,0])
        query=mx.array(qbits).view(mx.bfloat16).reshape(1,4,1,128)
        keys=mx.array(kbits).view(mx.bfloat16).reshape(1,1,n,128)
        vals=mx.array(vbits).view(mx.bfloat16).reshape(1,1,n,128)
        mx.eval(query,keys,vals)
        native=mx.fast.scaled_dot_product_attention(query,keys,vals,scale=1/math.sqrt(128),force_fused=True)
        assert native.dtype==mx.bfloat16 and native.shape==(1,4,1,128)
        raw_native=native.view(mx.uint16)
        widened=native.astype(mx.float32)
        mx.eval(raw_native,widened)
        u2=np.asarray(raw_native).reshape(4,128)
        words=np.array(widened,copy=True).reshape(4,128)
        assert np.array_equal(bf16(u2).view("<u4"),words.view("<u4"))
        output_hash=digest(words.tobytes())
        assert output_hash==receipt["issued_sha256"]["fused_dense"]==row["trials"][0]["complete"]["word_sha256"]
        (a.destination/f"native-{off}.f32").write_bytes(words.astype("<f4").tobytes())
        with np.load(a.packet/f"control-{off}.npz") as ctl:
            sampled=ctl["cpu"].astype("f8")
        ref_d,ref_energy,ref_n=np.zeros(4),np.zeros(4),np.zeros((4,128))
        dlow,elow=np.zeros(4),np.zeros(4)
        rlo,rhi=np.zeros((4,128)),np.zeros((4,128))
        q=bf16(qbits).astype("f8")
        for start in range(0,n,511):
            k=bf16(kbits[start:start+511]).astype("f8")
            v=bf16(vbits[start:start+511]).astype("f8")
            wt=np.exp(np.einsum("hd,rd->hr",q,k,optimize=False)/math.sqrt(128))
            assert np.all(np.isfinite(wt)) and np.min(wt)>0
            ref_d+=wt.sum(axis=1)
            ref_n+=np.einsum("hr,rc->hc",wt,v,optimize=False)
            ref_energy+=np.einsum("hr,r->h",wt,np.einsum("rd,rd->r",v,v,optimize=False),optimize=False)
            wl,wu=iv.exp_bounds(*iv.scores(q,k))
            assert np.all(np.isfinite(wu))
            dlow=np.maximum(0.,iv.down(dlow+iv.positive_sum_bounds(wl,axis=1)[0]))
            e=np.maximum(0.,iv.down(iv.norm_bounds(v)[0]**2))
            block=np.maximum(0.,iv.down(wl*e))
            elow=np.maximum(0.,iv.down(elow+iv.positive_sum_bounds(block,axis=1)[0]))
            for h in range(4):
                dlo=iv.down(v-words[h])
                dhi=iv.up(v-words[h])
                low=iv.down(dlo*np.where(dlo>=0,wl[h,:,None],wu[h,:,None]))
                high=iv.up(dhi*np.where(dhi>=0,wu[h,:,None],wl[h,:,None]))
                rlo[h]=iv.down(rlo[h]+iv.sum_bounds(low,axis=0)[0])
                rhi[h]=iv.up(rhi[h]+iv.sum_bounds(high,axis=0)[1])
        upper=iv.norm_bounds(np.maximum(np.abs(rlo),np.abs(rhi)))[1]
        ratios=[upper_ratio(u,d,e) for u,d,e in zip(upper,dlow,elow)]
        for u,d,e in zip(upper,dlow,elow):
            assert Fraction(float(u))**2<=Fraction(float(d))*Fraction(float(e))/400
        truth=ref_n/ref_d[:,None]
        scale=np.sqrt(ref_energy/ref_d)
        observed={key:(np.linalg.norm(x-truth,axis=1)/scale).tolist() for key,x in
                  (("sampled",sampled),("fused_dense",words.astype("f8")))}
        for key,arr in observed.items():
            assert np.allclose(arr,receipt["observed_weighted_RMS"][key],atol=1e-12,rtol=1e-10)
        assert np.all(np.asarray(observed["fused_dense"])<=ratios)
        report["cases"].append(dict(offset=off,raw_native_bf16_sha256=digest(u2.tobytes()),
              widened_native_fp32_sha256=output_hash,observed_weighted_RMS=observed,
              independent_direct_residual_ratio_upper=ratios,
              authored_moment_ratio_upper=row["trials"][0]["complete"]["bounds"]))
    (a.destination/"native.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()

