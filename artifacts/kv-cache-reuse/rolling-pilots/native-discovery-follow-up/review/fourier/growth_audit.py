"""Witness eligibility and independent bounds for the frozen widening construction."""
import argparse
from decimal import Context, Decimal
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np

BASE=Path(__file__).parent
sys.path.insert(0,str(BASE/'frozen'))
import native_input as ni
import finite_root as fr
import serve_root as srv
import growth_fixture as growth


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('receipt',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    srv.d.setup(srv.REPO)
    d=srv.d
    v=np.zeros((64,128))
    v[:,16]=1.
    x=v[0].astype('<f4')
    hnorm=float(d.iv.norm_bounds(v)[1].max())
    zlight=np.empty((0,128))
    record,anchor=d.gate.check(32,(d.issuer.glo,d.issuer.ghi),hnorm,(np.ones(64),np.ones(64)),v,
                               zlight,np.array([],dtype=int),np.zeros(0),x,0)
    allowance=d.approx.allowed_mass(record,x,hnorm,(63.,66.),hnorm)
    assert anchor==0 and not record['bonus']
    assert record['poisson_count'][1]<15 and record['variance_upper']<.001 and record['increment_upper']<.008
    assert record['bennett_radius_upper'] < .4 and record['arithmetic_residual_upper']<.01
    assert record['output_center_distance_upper']<.01 and record['Q_lower']>63 and allowance>1
    ctx=Context(prec=100)
    y=Decimal('3.2')
    be=Decimal('0.001')/Decimal('0.008')**2*((1+y)*ctx.ln(1+y)-y)
    # Widening both variance and increment to these constants is conservative.
    assert be>35 and float(be)>record['exponent_required_upper']
    assert F(fr.epos(1.001,65536))<1
    prev=None; finite=[]
    for r in json.loads(args.receipt.read_bytes()):
        m=r['m'];s=m.bit_length()-1
        q,k,vw=growth.keys_and_values(m)
        if prev is not None:
            oldk,oldv=prev
            assert np.array_equal(oldk,k[:len(oldk)]) and np.array_equal(oldv,vw[:len(oldv)])
        prev=k,vw
        dec=ni.native(k)
        assert np.all(dec[m:m+64,:4]==s*s)
        assert np.count_nonzero(dec[:m].max(1))==64*(s-8)
        truth=(m-7768)*math.exp(-s*s/math.sqrt(2))
        assert all(truth<=c<=5*m*math.exp(-s*s/math.sqrt(2)) for c in r['root_B'])
        assert r['pivot']==[m]*4 and r['word_allow_lower'][0]>min(r['root_B'])
        assert r['stops']==[13]*4 and r['K_B']==2824064 and r['V_B']==16384
        # Direct rendered x=e16; every negative row has zero logit, hence unit weight
        # before pivot shifting. The exact value norm on every input row is 1.
        neg=(ni.native(vw)[:,16]<0)
        assert np.all(dec[neg]==0)
        norm=64+sum(64*math.exp((t*t-s*s)/math.sqrt(2)) for t in range(8,s))
        zer=int((dec.max(1)==0).sum())
        norm += zer*math.exp(-s*s/math.sqrt(2))
        exact_rms=2*int(neg.sum())*math.exp(-s*s/math.sqrt(2))/norm
        assert exact_rms<=r['worst_RMS']*(1+1e-10)
        expected=np.tile(x,(4,1)).astype('<f4').tobytes()
        assert hashlib.sha256(expected).hexdigest()==r['output_sha256']
        finite.append(dict(m=m,omitted=m-7768,original_RMS=exact_rms,root_upper=max(r['root_B']),
                           forced_original_pivot=m,hidden_sum=truth))
    # Probe the recorded finite BF16 constructor at its next unrepresentable odd square
    # without building a 131072-row dense array.
    assert int(np.float32(17**2).view('uint32') & 65535)!=0
    try:
        growth.bf(float(17**2))
    except AssertionError:
        wider='BF16 cannot encode the integer 289 exactly'
    else:
        raise AssertionError('expected unsupported odd square')
    r13=max(7768,64*14)
    f13=min(1.,4*r13*2*256*math.exp(-25/math.sqrt(2)))
    beta=math.sqrt(2)/math.log(2)
    assert beta>2
    # Equal native keys are a legitimate geometry with an undefined learned inverse.
    # Positive external covariance does not repair the first covariance inverse.
    external=np.repeat(np.eye(128,dtype=float)[:,None,:],4,axis=1)
    zero=np.broadcast_to(np.zeros((1,128)),(65024,128))
    get=ni.publisher_input
    try:
        ni.publisher_input=lambda phase:(zero,np.arange(65024),np.ones((4,128)),external)
        ni.calibrated(0,7000,768)
    except np.linalg.LinAlgError as e:
        failed=f'{type(e).__name__}: {e}'
    else:
        raise AssertionError('expected singular learned cold-key covariance')
    finally:
        ni.publisher_input=get
    out=dict(gate_J=32,tau=float(d.issuer.glo[32]),poisson_count=record['poisson_count'],
             variance=record['variance_upper'],increment=record['increment_upper'],
             radius=record['bennett_radius_upper'],arithmetic_residual=record['arithmetic_residual_upper'],
             center_distance=record['output_center_distance_upper'],energy_lower=record['Q_lower'],
             direct_acceptance_conservative_63_66=float(allowance),enlarged_bennett_exponent=str(be),
             no_hit_event_complement_bound_at_s13=f13,exponent_original_ideal_marks=beta,
             finite_root_radius_at_variance_1_001=fr.epos(1.001,65536),
             recovered_finite_receipts=finite,first_unrepresentable_BF16_sink_height=wider,
             learned_all_equal_cold_keys_result=failed)
    args.out.write_text(json.dumps(out,indent=2)+'\n')
    print('J=32',record['bennett_radius_upper'],float(allowance),'exponent',beta,'exception',failed)
if __name__=='__main__':
    main()
