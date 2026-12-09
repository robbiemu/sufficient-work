"""Exercise paid fallback at zero energy and at an off-domain, cancellation-prone query."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

import dither_mass as d


def completion(q,k,v,ids,m,chosen,B,seed,vmax,setup):
    store=d.issuer.ValueStore(v,m)
    sparse=d.issue(q,store,ids,m,len(k),chosen,B,seed,vmax)
    assert not sparse['issued']
    receipt=d.complete(q,k,v,m,chosen,store,sum(setup.values()))
    assert receipt['earlier_raw_K_B']+receipt['remaining_raw_K_B']==k.nbytes
    assert receipt['earlier_raw_V_B']+receipt['remaining_raw_V_B']==v.nbytes
    assert receipt['K_B']==k.nbytes+sum(setup.values()) and receipt['V_B']==v.nbytes
    return dict(sparse_reason=sparse['reason'],sunk_setup=setup,**receipt)


def zero_fixtures():
    q=np.ones((1,128))
    k=np.zeros((3,128),dtype='<u2')
    k[1,0]=0xc280
    ids=np.array([0]);m=2
    chosen=d.raw_subset(q,k,ids,m,len(k))
    B=np.array([.004]);seed=d.pr.ref.seed_for(('smollm3','example',3,17,0,2),0)
    assert math.exp(-64/math.sqrt(128))<B[0]
    result={}
    for name,cap in [('all-zero',0.),('hidden-energy',1.)]:
        v=np.zeros_like(k)
        if cap:
            v[1,0]=0x3f80
        got=completion(q,k,v,ids,m,chosen,B,seed,cap,dict(packed_setup_B=128))
        if cap:
            assert got['sparse_reason']=='unavailable-known-mass-or-energy'
            w=math.exp(-64/math.sqrt(128))
            x=np.zeros((1,128),dtype='<f4');x[0,0]=w/(2+w)
        else:
            assert got['sparse_reason']=='zero-or-unavailable-pool-norm'
            x=np.zeros((1,128),dtype='<f4')
            assert got['directed_RMS_bounds']==[0.]
        assert got['output_FP32_sha256']==d.sha(x.tobytes()) and max(got['directed_RMS_bounds'])<.05
        result[name]=got
    return result


def cancellation():
    m,n=128,129
    k=np.zeros((n,128),dtype=float);k[:,0]=2.**50;k[64:,1]=16.
    raw=d.bf16(k)
    v=np.zeros_like(k);v[:,0]=-1.;v[64:,0]=1.
    value=d.bf16(v)
    q=np.zeros((1,128));q[0,:2]=[2.**50,1.]
    ids=np.array([0]);chosen=d.raw_subset(q,raw,ids,m,n)
    # One ordinary 128-row run, with a 20-byte code for all 127 unretained rows.
    bank=(np.eye(128,dtype='<i2')*512).tobytes()
    widths=np.ones(128,dtype='u1');widths[:32]=2
    run=dict(rails=bytes(512),native=d.bf16(np.stack([k[:m].min(0),k[:m].max(0)])).tobytes(),
             ranks=[bytes(128)],codes=[bytes(d.line(127*20))],descriptor=bytes(128))
    B,failure=d.eligible_upper(q,bank,widths.tobytes(),[run],0,chosen['pivot_low'])
    assert B is None and 'lattice' in failure['detail']
    setup=dict(bank_B=len(bank)+len(widths)+len(run['native']),rails_B=len(run['rails']),
               rank_B=len(run['ranks'][0]),code_B=len(run['codes'][0]),descriptor_B=len(run['descriptor']))
    # The reference reserves the complete packed attempt, even though this
    # range rejection occurs before the first projected cell score.
    got=completion(q,raw,value,ids,m,chosen,B,11,1.,setup)
    assert got['sparse_reason']=='projection-domain'
    r=math.exp(16/math.sqrt(128))
    x=np.zeros((1,128),dtype='<f4');x[0,0]=(65*r-64)/(65*r+64)
    old=np.exp(q@k.T/math.sqrt(128)-(q@k.T/math.sqrt(128)).max())
    bad=float(((old@v)/old.sum())[0,0])
    assert abs(bad-float(x[0,0]))>.5
    assert got['output_FP32_sha256']==d.sha(x.tobytes()) and max(got['directed_RMS_bounds'])<.05
    return dict(eligibility_detail=failure['detail'],shifted_proposal=float(x[0,0]),
                unshifted_binary64_proposal=bad,**got)


def compare(a,b):
    if isinstance(a,dict):
        for k,x in a.items():
            compare(x,b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b,strict=True):
            compare(x,y)
    else:
        assert a==b


def main():
    ap=argparse.ArgumentParser()
    for arg in ('repo','original','corrected','out'):
        ap.add_argument(arg,type=Path)
    a=ap.parse_args();d.setup(a.repo)
    reviewed={}
    for tag in ('paid','recent-boundary'):
        prior=a.original/(tag+'.json')
        fixed=a.corrected/(tag+'-final.json')
        compare(json.loads(prior.read_bytes()),json.loads(fixed.read_bytes()))
        reviewed[tag]=dict(original=d.sha(prior.read_bytes()),corrected=d.sha(fixed.read_bytes()),all_original_fields_equal=True)
    data=dict(source=d.sha((a.corrected/'dither_mass.py').read_bytes()),original_fields=reviewed,
              examples=zero_fixtures()|dict(cancellation=cancellation()))
    with a.out.open('x') as f:
        json.dump(data,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')

if __name__=='__main__':
    assert __debug__
    main()
