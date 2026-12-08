"""Exact arithmetic, addressed refinement, and growing-width fixtures."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import struct

import numpy as np

import conditional_hull as mod


def check_score(exact, emitted):
    bound=Fraction(float(emitted))
    if exact>=0:
        assert bound>=0 and exact*exact<=mod.D*bound*bound
    elif bound<0:
        assert exact*exact>=mod.D*bound*bound


def check_arithmetic():
    source=np.random.default_rng(20261208)
    cases=[[(-3,0),(-1,2)], [(-32,0),(-7,1)], [(5,0),(-2,5)], [(0,0)]]
    for _ in range(288):
        cases.append(list(zip(source.integers(-4096,8192,size=16).tolist(),
                              source.integers(0,4096,size=16).tolist(),strict=True)))
    for rows in cases:
        table=np.array([max(slope*r+s for s,r in rows) for slope in mod.SLOPES],dtype=np.int16)
        max_radius=max(r for _,r in rows)
        for li,u in ((0,0.), (0,2.75), (65536,0.), (65536,1.),
                     (65536,np.nextafter(1.,2.)), (65536,2.5), (65536,np.nextafter(4.,1.)),
                     (65536,4.), (65536,np.nextafter(4.,5.)), (65536,5.5), (333333,12.345)):
            coeff=mod.conditional_coefficients([(li,u,0.)])
            upper=mod.conditional_bound(table[None,:],coeff,[max_radius/128],np.zeros(1),0.,np.zeros(1))[0]
            truth=max((Fraction(li,65536)*s+Fraction(float(u))*r)/128 for s,r in rows)
            check_score(truth,upper)
    return len(cases)*11


def bf16(x):
    return (np.asarray(x,dtype='<f4').view('<u4')>>16).astype('<u2')


def writer(identity_scale):
    book=np.zeros((),dtype=mod.POLY)
    book['a'][:,0]=4096
    book['M']=np.broadcast_to(np.eye(128,dtype=np.int16)*identity_scale,(4,128,128))
    books=[book.tobytes()]*2
    return mod.Writer(books,mod.ph.Records(np.eye(128,dtype=np.int64)*512,np.full(128,2,dtype=int)))


def check_native():
    native=np.zeros((129,128),dtype='<u2')
    native[:16,0]=bf16(-3.);native[16:32,0]=bf16(3.)
    x=np.zeros((4,128),dtype=float);x[:,0]=1.;x[:,1]=[0.,.25,.625,1.25]
    w=writer(1024);w.write(native,128)
    qr=mod.Reader(w,x,0,'conditional',{})
    assert qr.ledger()['conditional_lines']==qr.ledger()['fine_codes']==0
    top=qr.get((0,128))
    assert min(top)>0
    negative=qr.get((0,16)); positive=qr.get((16,16))
    assert negative[0]<0. and positive[0]>0.
    for signed, caps in ((-3,negative),(3,positive)):
        for bound in caps:
            check_score(Fraction(signed),bound)
    only_conditional=qr.ledger()
    assert only_conditional['conditional_lines']==128 and only_conditional['fine_codes']==0
    qr.get((0,8))
    assert qr.ledger()['fine_codes']==512 and qr.ledger()['conditional_lines']==128
    return dict(parent_cap=top.tolist(),negative_block_cap=negative.tolist(),positive_block_cap=positive.tolist(),
                pre_fine=only_conditional,first_fine=qr.ledger())


def check_growth():
    w=writer(1024)
    n=16512
    native=np.zeros((n,128),dtype='<u2')
    native[0,0]=bf16(1.)
    w.write(native,16256)
    assert set(w.refinement)=={(128,0),(128,1)}
    assert sum(map(len,w.refinement.values()))==2*16256
    old=mod.Reader(w,np.zeros((4,128)),0,'conditional',{})
    w.write(native,16384)
    assert set(w.refinement)=={(256,0),(256,1)}
    assert sum(map(len,w.refinement.values()))==2*16384
    assert w.history[-1]['conditional_retired_B']==2*16256
    assert w.history[-1]['conditional_write_B']==2*16384
    assert w.history[-1]['old_joint_raw_reads_if_fused_B']==16256*256
    old.get((0,16))
    assert old.ledger()['conditional_lines']==128
    w.write(native,n)
    assert sum(map(len,w.refinement.values()))==2*16384
    assert w.history[-1]['conditional_write_B']==0
    new=mod.Reader(w,np.zeros((4,128)),0,'conditional',{})
    new.get((16384,16))
    assert new.ledger()['conditional_lines']==0
    return dict(publications=w.history,reached_old_generation=old.ledger()['conditional_lines'],
                trailing_nonrefined_region=new.owner(16384))


def check_overflow():
    w=writer(28672)
    native=np.zeros((129,128),dtype='<u2')
    native[:64,1]=bf16(16.);native[64:128,1]=bf16(-16.)
    vals=np.zeros_like(native);vals[:,0]=bf16(1.)
    w.write(native,128,vals)
    assert 'conditional block support' in w.disabled,w.disabled
    reference=dict(pool=128,visible=129,offset=0,split=dict(query_K_B=129*256),signed=dict(query_K_B=129*256))
    result=mod.serve_one(w,np.zeros((4,128)),native,vals,reference,{},65536,'conditional',struct.unpack('<d',w.norm)[0])
    assert result['fallback'] and max(result['normalized_error_ceiling'])<=.05
    assert result['fallback_K_B']==result['fallback_V_B']==129*256
    assert result['paid_K_B']==129*256+128
    return result


def main(repo,cfg,out):
    mod.configure(repo,cfg)
    receipt=dict(exact_signed_coefficient_cases=check_arithmetic(),physical=check_native(),
                 growth=check_growth(),overflow=check_overflow(),
                 source_sha256=mod.ph.prior.digest(Path(mod.__file__)))
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(receipt['exact_signed_coefficient_cases'],receipt['physical']['negative_block_cap'],receipt['overflow']['reason'])


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for name in ('repo','cfg','out'):
        ap.add_argument(name,type=Path)
    main(**vars(ap.parse_args()))
