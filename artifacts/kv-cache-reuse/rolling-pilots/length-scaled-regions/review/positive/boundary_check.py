"""Two proof boundaries, a real BF16 exact refinement on a diagnostic threshold, and a dense completion."""
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path
import sys

import numpy as np


def proof():
    h=F(1,2048)
    theta=F(7754,10000)
    lower_sin=theta-theta**3/6+theta**5/120-theta**7/5040
    assert lower_sin>F(7,10)
    ideal=1-theta/F(314159,100000)
    assert ideal>F(753,1000)
    rounding=2*F(8,10)*F(11314,1000)*h/2
    tv=128*(2*h*h+F(1,10**9))
    p=F(187,250)
    assert ideal-rounding-tv-F(1,10**28)>p
    rec=p**14+14*(1-p)*p**13
    miss=(1-rec)**80
    assert miss<F(1,2000)
    # U(R) need not increase with R even for observations (0,1).
    r=F(10001,10000)
    assert F(1,500)*r*(r-1)>(r-1)**2
    endpoint=float(r)-math.sqrt(float(F(1,500)*r*(r-1)))
    assert endpoint<1
    # Rare large importance observations: positive-mass misses and deterministic heavy entries.
    prob=F(1,10**6)
    high=10**6
    assert (1-prob)*0+prob*high==1
    assert (1-prob)**20>F(999,1000)
    return dict(ideal_one_bit_lower=str(ideal),two_rounding_union_upper=float(rounding),
                finite_coordinate_TV_union_upper=float(tv),one_bit_lower=str(p),
                table_miss_80=float(miss),varying_range=dict(samples=[0,1],delta='1/500',
                        endpoint_at_1=1.,endpoint_at_1_0001=endpoint),
                rare_importance=dict(high_probability='1/1000000',high_observation=high,mean=1))


def native(args):
    sys.path.insert(0,str(args.profiles.resolve()))
    import compact as c
    original_locate=c.locate
    case={}

    def inspect(cal,off,h,where,operands=None,header_path=None):
        info,context=original_locate(cal,off,h,where,operands,header_path)
        if h==0:
            center,M,ui=context
            ids=info['candidate_ids']
            k=c.root.native(c.live()[0][ids])
            zi=np.rint((k-center)@M*(4096/(2*np.pi))).astype('i8')
            dsq=((zi*256-ui)**2).sum(1)
            closest=int(dsq.argmin())
            dist=math.sqrt(int(dsq[closest]))*math.pi/2**19
            # A nonnative preset solely to force an actual 2/3/4-bit and BF16 refinement, then exact completion.
            r=math.ceil((dist+1/16)*256)/256
            case.update(original_radius=info['angular_threshold'],injected_radius=r,selected_candidate=int(ids[closest]),
                        distance=dist,hash_postings=len(ids))
            info=dict(info,angular_threshold=r)
        return info,context

    c.locate=inspect
    original_refine=c.signed_refine
    actual=[]
    def watch(kw,ids,center,M,ui):
        result=original_refine(kw,ids,center,M,ui)
        actual.append((ids.tolist(),result))
        return result

    c.signed_refine=watch
    setup=[(8192,None,500),(0,None,500),(0,None,500),(8192,None,500)]
    row=c.run('all',127,setup,compact_head=c.reader(8,True))
    assert len(actual[0][0])>0 and case['selected_candidate'] in actual[0][0]
    assert actual[0][1]<case['injected_radius'] and row['heads'][0]['cap']>=1
    assert not row['issued'] and row['reason']=='pivot'
    assert row['charged_complement_keys']==len(set(actual[0][0])|set(actual[1][0]))
    d=row['dense_completion'];n=65216
    assert d['earlier_raw_K_B']==256*row['exact_keys'] and d['earlier_raw_K_B']+d['remaining_raw_K_B']==256*n
    assert d['earlier_raw_V_B']+d['remaining_raw_V_B']==256*n
    assert d['K_B']==row['metadata_B']+n*256 and d['V_B']==n*256
    spec=json.loads((args.profiles/'ruler-global.json').read_text())[0]['dense_completion']
    assert d['output_FP32_sha256']==spec['output_FP32_sha256']
    case.update(exact_refinement_ids=actual[0][0],lower_after_refinement=actual[0][1],reason=row['reason'],
                charged_raw_union=row['charged_complement_keys'],query_metadata_B=row['metadata_B'],dense=d)
    return case

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--profiles',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    args.out.write_text(json.dumps(dict(proof=proof(),forced_refinement=native(args)),indent=2)+'\n')
