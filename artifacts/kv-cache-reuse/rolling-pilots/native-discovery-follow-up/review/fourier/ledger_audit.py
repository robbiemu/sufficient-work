"""Independent backing accounting and numerical comparison of every fixed-policy call."""
from pathlib import Path
import argparse
import hashlib
import json
import math


def read(p):
    return json.loads(p.read_bytes())


def line(n):
    return math.ceil(n/128)*128


def positive(x):
    return int(x>0)


def main():
    ap=argparse.ArgumentParser()
    for x in ('source','repo','out'):ap.add_argument(x,type=Path)
    args=ap.parse_args()
    cases=read(args.source/'matched.json')['cases']
    pr=args.repo/'artifacts/kv-cache-reuse/rolling-pilots/regional-hull'
    packed=read(pr/'packed-backing/paid64-final-center.json')
    prev=read(pr/'finite-dither/paid.json')['endpoints']
    packed_rows=next(c for c in packed['cases'] if c['nominal']==65536)['rows']
    results=[]
    for length,cal in ((65536,'all'),(16384,'ruler'),(32768,'ruler'),(65536,'ruler')):
        base=next(c for c in cases if c['nominal']==length)
        rd=args.source/('replay' if cal=='all' else 'ruler-'+str(length))
        root_B=0
        for ph in range(2):
            d=rd/f'physical-7000-{ph}'
            root_B+=sum(line(f.stat().st_size) for f in d.glob('*.bin'))
        assert root_B==1638144
        comp=[]
        for j,r in enumerate(base['rows']):
            off=r['offset']
            f=rd/(('cold.json' if off==0 else 'seal.json') if cal=='all' and off in (0,383) else f'paid-{off}.json')
            pc=read(f)
            assert pc['archive_sha256']==base['archive_sha256'] and pc['visible']==r['visible']
            n,m=r['visible'],r['pool']
            cold=base['publication'][0]['pool']
            hdrB=4*line(128*128*4+2*128*4+28+66*12*4)
            coefB=4*line(2*65536)
            rankB=line(7768*2)
            descB=128*(j+1)
            side=hdrB+coefB+rankB+descB
            assert side==pc['header_B']+pc['coefficient_B']+pc['rank_B']+pc['descriptor_B']
            assert pc['attempted_query_K']==side+256*(7768+n-cold)
            if not pc['issued']:
                assert pc['query_K']==side+256*n and pc['query_V']==256*n
            joint=pc['query_K']+pc['query_V']
            delta={k:r[k]['query_K_B']+r['common']['V_B']-joint for k in ('signed','split')}
            publication={k:256*(n-cold)+sum(t['layouts'][k]['fused_K_write_B']+t['layouts'][k]['directory_old_read_B']
                                         for t in base['publication'][:j+1]) for k in ('signed','split')}
            assert r['common']['norm_read_B']==pc['norm_B']==128
            assert all((rd/f'append-{i}.bin').stat().st_size==128 for i in range(1,j+1))
            comp.append(dict(offset=off,issued=pc['issued'],reason=pc.get('failed'),candidate_K=pc['query_K'],candidate_V=pc['query_V'],
                             savings=delta,writer=root_B+128*j+256*n,reference_writer=publication))
        pub={k:comp[-1]['writer']-comp[-1]['reference_writer'][k] for k in ('signed','split')}
        t2={k:-pub[k]+sum(c['savings'][k] for c in (comp[0],comp[-1])) for k in pub}
        t4={k:-pub[k]+sum(c['savings'][k] for c in comp) for k in pub}
        r=dict(length=length,cal=cal,rows=comp,two_call_fused_saving=t2,four_call_fused_saving=t4,
               publication_excess_after_three_seals=pub,
               two_phase_standalone_reference_cold_K_input=2*base['publication'][0]['pool']*256,
               cold_row_frequency_pairs=8*65536*(cold-7768),
               cold_row_coordinate_approximating_products=8*65536*(cold-7768)*128,
               audit_pairs=8*2**20,field_multiplies_per_call=4*65536*66*11,
               phase_coordinate_products_per_call=4*65536*128)
        if cal=='all':
            r['joint_savings_against_previous_finite_dither']=[
                p['query_K_B']+p['issuer']['values']-c['candidate_K']-c['candidate_V'] for p,c in zip(prev,(comp[0],comp[-1]))]
            reference = [(r['paid_K_B'],r['V_B']) for r in packed_rows]
            assert reference==[(3054848,148224),(2320256,97536)]
            r['joint_savings_against_prior_packed_layout']=[
                pk+pv-c['candidate_K']-c['candidate_V'] for (pk,pv),c in zip(reference,(comp[0],comp[-1]))]
        results.append(r)
        print(length,cal,sum(t['issued'] for t in comp),t2,t4)
    growth=read(args.source/'growth.json')
    assert [r['m'] for r in growth]==[8192,16384,32768,65536]
    for row in growth:
        s=row['m'].bit_length()-1
        # Exact logit is 8*s*s/sqrt(128). The omitted zero keys all have unit unshifted weight.
        truth=(row['m']-7768)*math.exp(-(8*s*s)/math.sqrt(128))
        assert all(.999999999<x/truth<1.000000001 for x in row['sample_dense_ordinary'])
        assert row['issued'] and row['K_B']==2824064 and row['V_B']==16384
        assert row['pivot']==[row['m']]*4 and row['stops']==[13]*4
    args.out.write_text(json.dumps(dict(policies=results,synthetic=growth),indent=2)+'\n')

if __name__=='__main__':
    main()
