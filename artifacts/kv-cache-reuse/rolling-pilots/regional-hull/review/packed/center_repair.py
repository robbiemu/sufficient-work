"""Check corrected center quantization on every finite FP16 word and tiny native pages."""
import argparse
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import numpy as np


def main(source,repo,cfg,out):
    spec=importlib.util.spec_from_file_location('corrected_centers',source)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    m.configure(repo,cfg)
    bits=np.arange(65536,dtype='<u2')
    possible=bits[(bits&0x7c00)!=0x7c00].view('<f2').astype(float)
    units=np.ldexp(possible,m.ph.K_SHIFT)
    stored=np.ldexp(np.rint(units),-m.ph.K_SHIFT).astype('<f2').astype(float)
    m.ph.checked_lattice(stored,m.ph.K_SHIFT,'snapped exhaustive half')
    assert np.array_equal(np.ldexp(stored,m.ph.K_SHIFT),np.rint(units))
    assert (np.abs(possible-stored)).max()==2**-24
    assert np.array_equal(possible[units==np.rint(units)],stored[units==np.rint(units)])
    k=np.zeros((128,128),dtype='f4')
    k[0,0]=2**-17
    k[0,1]=2**-7; k[1,1]=2**-17
    k[0,2]=-2**-7; k[1,2]=-2**-17
    k[0,3]=-3*2**-17
    native=(k.view('<u4')>>16).astype('<u2')
    assert np.array_equal(m.ph.prior.decode(native),k)
    q=np.eye(128,dtype=float)[:4].copy()
    book=np.zeros((),dtype=m.POLY)
    book['a'][:, :]=4096*q
    book['M']=4096*np.eye(128,dtype=np.int16)[None]
    w=m.Writer([book.tobytes()]*2,m.ph.Records(512*np.eye(128,dtype=np.int64),np.full(128,2,dtype=int)))
    w.write(native,128)
    assert not w.disabled
    reader=m.Reader(w,q,0,'conditional',{})
    packed=np.frombuffer(w.records[128,0],dtype=m.REGION)
    center=packed['center'][0]
    truth=k.mean(axis=0)
    expect=np.ldexp(np.rint(np.ldexp(truth,m.ph.K_SHIFT)),-m.ph.K_SHIFT)
    assert np.array_equal(center,expect)
    checks=0
    for start in range(0,128,16):
        cap=reader.get((start,16))
        for h in range(4):
            raw=Fraction(float(np.max(k[start:start+16,h])))
            upper=Fraction(float(cap[h]))
            assert (upper>=0 and raw<=0) or (raw>=0 and upper>=0 and raw*raw <= 128*upper*upper) or (upper<0 and raw<0 and raw*raw>=128*upper*upper)
            checks+=1
    saved=dict(source_sha256=sha256(source.read_bytes()).hexdigest(),all_finite_half_words=len(possible),
               altered_half_words=int(np.count_nonzero(units!=np.rint(units))),max_shift=2**-24,
               original_means_in_half_subnormal_units=np.ldexp(truth[:4],24).astype(int).tolist(),
               stored_native_lattice_units=np.ldexp(center[:4].astype(float),23).astype(int).tolist(),
               exact_row_cap_inequalities=checks)
    out.write_text(json.dumps(saved,indent=2,sort_keys=True)+'\n')
    print(saved)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for field in ('source','repo','cfg','out'):
        p.add_argument(field,type=Path)
    main(**vars(p.parse_args()))
