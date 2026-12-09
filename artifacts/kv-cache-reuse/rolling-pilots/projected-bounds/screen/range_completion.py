#!/usr/bin/env python3
"""Buy and certify the dense FP32 replacement after the checked range witness."""

import argparse
from fractions import Fraction as F
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np


def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def dense_words(q,key,value,iv,gate):
    lo,hi=iv.scores_shifted_exact(q,key)
    wl,wu=iv.exp_bounds(lo,hi)
    # The nominal exponent takes the upper endpoint of the exact shifted
    # score. The returned words pass the original-weight residual below.
    nominal=np.exp(hi)
    x=((nominal@value)/nominal.sum(1,keepdims=True)).astype("<f4")
    e=gate.positive_lo(iv.norm_bounds(value)[0]**2)
    out=[]
    for h,z in enumerate(x.astype("f8")):
        den=gate.pslo(wl[h])
        energy=gate.pslo(gate.positive_lo(wl[h]*e))
        if not den>0.:
            raise ArithmeticError("dense output has no positive denominator bound")
        if np.all(z==0.) and (energy==0.):
            # With an exactly zero output, the squared relative error is
            # bounded by the normalized weight of nonzero value rows.
            support=np.any(value!=0.,axis=1)
            mass=iv.positive_sum_bounds(wu[h,support])[1] if support.any() else 0.
            if F(float(mass))*400>F(float(den)):
                raise ArithmeticError("dense output certificate unavailable at the zero-energy boundary")
            out.append(float(iv.sqrt_upper(iv.up(mass/den))) if mass>0. else 0.)
            continue
        rxlo,rxhi=gate.vector_sum(wl[h],wu[h],iv.down(value-z),iv.up(value-z))
        radius=float(gate.box_norm(rxlo,rxhi))
        if not (den>0 and energy>0 and 400*F(radius)**2<=F(den)*F(energy)):
            raise ArithmeticError("dense output certificate unavailable")
        out.append(gate.upper_ratio(radius,den,energy))
    return x,out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for field in ("repo","checked_packet","out"):
        ap.add_argument(field,type=Path)
    a=ap.parse_args()
    assert __debug__
    sys.path.insert(0,str(a.checked_packet))
    import physical_rows as p
    import kv_cert_intervals as iv
    gate=load("gate",a.repo/"artifacts/kv-cache-reuse/rolling-pilots/directed-sampled-output/gate.py")
    words=np.zeros((129,128),dtype="<u2")
    words[:128,0],words[128,0]=0x4280,0x3f80
    qwords=np.zeros((1,128),dtype="<u2")
    qwords[0,0]=0x5000
    vwords=np.zeros_like(words)
    vwords[:84,0],vwords[84:,0]=0x3f80,0xbf80
    q=p.prior.decode(qwords)
    pub=p.Records(np.eye(128,dtype=np.int64)*512,np.full(128,2,dtype=np.int64))
    pub.write(words[:128])
    try:
        p.Reader(pub,q)
    except p.ReaderDomainError as exc:
        x,bounds=dense_words(q,p.prior.decode(words),p.prior.decode(vwords),iv,gate)
        assert float(x[0,0])==.3125 and np.count_nonzero(x)==1
        sunk_bank=p.align(len(pub.basis_B)+len(pub.widths_B)+len(pub.global_grid()))
        sunk_pages=p.align(len(pub.rails))
        record=dict(reason=str(exc),normalized_error_ceiling=bounds,original_exact_K_B=words.nbytes,
                    original_exact_V_B=vwords.nbytes,charged_upper_setup_B=sunk_bank+sunk_pages,
                    K_plus_setup_B=words.nbytes+sunk_bank+sunk_pages,coarse_codes_B=0,
                    emitted_FP32_sha256=p.prior.sha(x.tobytes()),emitted_first_word=float(x[0,0]),
                    source_sha256=p.prior.digest(a.checked_packet/"physical_rows.py"))
    else:
        raise AssertionError("the previously unsafe reader did not take dense completion")
    with a.out.open("x") as f:
        json.dump(record,f,indent=2,sort_keys=True)
        f.write("\n")
    print(record,flush=True)


if __name__=="__main__":
    main()
