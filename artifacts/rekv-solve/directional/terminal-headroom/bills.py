"""Price all validated development actions from the standalone receipt."""
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

def align(n):
    return 128*((n+127)//128)

def stage(n):
    return 2*align(4*n)

def cost(n):
    return n*16384+8192*int(n>0)

def main(path):
    reader=gzip.open if path.suffix=='.gz' else open
    with reader(path,'rt') as fh:
        rows=[json.loads(s) for s in fh]
    assert [r['i'] for r in rows]==list(range(128))
    assert len({tuple(r['id']) for r in rows})==128
    names=list(rows[0]['fixed'])
    assert len(names)==163 and all(list(r['fixed'])==names for r in rows)
    scores=np.array([[r['common']+cost(n) for n in r['fixed'].values()] for r in rows])
    dense=np.array([r['dense'] for r in rows])
    group=defaultdict(list)
    gross=np.array([r['common'] for r in rows])
    for i,r in enumerate(rows):
        work=r['id'][0].split('-')[0]
        group[f"{work}/L{r['id'][1]}/G{r['id'][2]}"].append(i)
    result=dict(groups=len(rows),common=int(gross.sum()),packed_dense=int(dense.sum()),fixed={},adaptive={})
    for k in [79,145,163]:
        v=scores[:,:k]
        best=v.sum(0).argmin()
        winners={}
        bench=np.zeros(len(rows),int)
        npages=0
        for part,ii in group.items():
            col=v[ii].sum(0).argmin()
            bench[ii]=v[ii,col]
            n=sum(rows[i]['fixed'][names[col]] for i in ii)
            npages+=n
            winners[part]=dict(name=names[col],bytes=int(sum(bench[ii])),pages=n)
        result['fixed'][k]=dict(best=names[best],best_bytes=int(sum(v[:,best])),conditional=int(bench.sum()),
                                pages=npages,hindsight=int(v.min(1).sum()),strata=winners)
    floor=scores.min(1)
    def summarize(bills):
        bills=np.array(bills)
        return dict(bytes=int(sum(bills)),dense_wins=int(sum(bills<dense)),
                    dense_p95=float(np.quantile(bills/dense,.95)),
                    saving_vs_conditional=int(sum(bench-bills)),
                    saving_vs_hindsight=int(sum(floor-bills)),
                    prompt_savings=(bench-bills).reshape(8,16).sum(1).tolist())
    result['adaptive']['QU']=summarize([r['q_bill'] for r in rows])
    for width in [64,32,16]:
        for style in ['split','selective','resident']:
            terms=defaultdict(int)
            bills=[]
            decisions=switches=actions=0
            for r in rows:
                local=defaultdict(int)
                local['common']=r['common']
                n=r['fixed']['MFR_0_0']
                local['stage']=stage(n)
                if r['active']:
                    decisions+=1
                    local['candidates']=2*align(width*len(r['candidates']))
                    arm=r['adaptive'][str(width)]
                    if style!='selective' or arm['switch']:
                        switches+=1
                        k=len(r['pilot'])
                        j=len(arm['tail'])
                        n=k+j
                        local['stage']=stage(k)+stage(j)
                        if style=='resident':
                            # One aligned 128 B message in each direction.
                            local['decision']=256
                        else:
                            local['second_checkpoint']=8192
                actions+=n
                local['first_checkpoint']=8192*int(n>0)
                local['pages']=16384*n
                bills.append(sum(local.values()))
                for k,v in local.items():
                    terms[k]+=v
            name=f'{width}/{style}'
            result['adaptive'][name]=dict(**summarize(bills),decisions=decisions,switches=switches,
                                          actions=actions,categories=terms)
            assert sum(terms.values())==sum(bills)
    states=[r for r in rows if 'oracle' in r]
    if states:
        improvements={r['i']:len(r['adaptive']['64']['tail'])-len(r['oracle']['tail']) for r in states}
        assert min(improvements.values())>=0
        free_oracle=[]
        for r in rows:
            if 'oracle' in r:
                n=len(r['pilot'])+len(r['oracle']['tail'])
            else:
                n=r['fixed']['FR_0_0_0']
            free_oracle.append(r['common']+cost(n))
        result['oracle']=dict(states=len(states),
            cheaper_subsets=sum(r['oracle']['cheaper_subsets'] for r in states),
            nodes_screens_exact=np.array([r['oracle']['counts'] for r in states]).sum(0).tolist(),
            extra_savings_in_pages={i:n for i,n in improvements.items() if n},
            all_states_one_wave_free_decisions=summarize(free_oracle))
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=='__main__':
    main(Path(sys.argv[1]))
