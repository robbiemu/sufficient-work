"""Retain one small Gram bank at a time. No network, weights or model execution."""
import sys
from pathlib import Path
from itertools import combinations

X=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(X/'angle-bits'))
from data import sweep,EXTRA,PRIMARY
from rule import IDS

SUBSETS = tuple(c for k in range(1,5) for c in combinations(range(64,68),k))
BOTH = (0,14)


def cumulative(raw):
    assert raw['ids']==list(range(68))
    layers=(len(raw['groups'])-3)//2
    assert raw['groups']==['head','embedding','final']+[
        a+str(i) for i in range(layers) for a in ('attn','mlp')]
    # Each suffix projection is public only if selected or used by the encoder.
    groups=[sweep.unpack(z) for z in raw['grams']]
    assert len(groups)==len(raw['groups'])
    current=groups[0]
    parts=[current]
    for j in range(1,layers):
        addition = [groups[-2*j],groups[-2*j+1]]
        if j==1:
            addition.append(groups[2])
        current=sweep.combine([(1,g) for g in [current]+addition])
        parts.append(current)
    return parts,sweep.combine([(1,g) for g in groups])


def banks():
    for task in PRIMARY:
        obj=sweep.load(sweep.SEL/'grams'/(task+'.json.gz'))
        assert obj['key']+'-'+obj['loss']==task
        parts,full=cumulative(obj)
        yield 'primary',task,'suffix',6,parts,full
    for model,k in EXTRA:
        task=model+'-'+k
        obj=sweep.load(sweep.SEL/'transfer'/(task+'.json.gz'))
        assert obj['model']==model and obj['key']==k
        parts,full=cumulative(obj)
        yield 'extra',task,'suffix',len(parts),parts,full
    report=sweep.load(sweep.REPORT)
    for task in sweep.TASKS:
        panel=sweep.Panel(task,report)
        obj=sweep.load(sweep.paths(task)[1])
        parts,full=cumulative(obj)
        assert full==panel.full and panel.head==parts[0]
        yield 'paired',task,'suffix',len(parts),parts,full
        lines=sweep.combine([(1,panel.head),(1,panel.key)])
        yield 'paired',task,'all',len(parts),[lines],full


def query(g,subset):
    return sum(g[i][j] for i in subset for j in subset)


def dots(g,subset):
    return [sum(g[i][j] for j in subset) for i in IDS]


def choices(name,parts,full):
    for subset in SUBSETS:
        q=query(full,subset)
        assert q>0
        powers=[query(g,subset) for g in parts]
        assert 0<powers[0] and powers==sorted(powers) and powers[-1]<q
        chosen=0 if name=='all' else next((i for i,z in enumerate(powers) if 10*z>=9*q),None)
        yield subset,chosen,q,(q-powers[chosen] if chosen is not None else None)


def check():
    from positive import positive
    from collections import Counter
    from math import comb
    counters=Counter()
    plans=Counter()
    old={(r['group'],r['task'],r['name'],r['tag']):r
         for r in sweep.load(X/'angle-bits/outcomes.json')}
    for group,task,name,layers,parts,full in banks():
        assert len(parts)==(1 if name=='all' else layers)
        assert all(0<parts[0][i][i] and parts[-1][i][i]<full[i][i]
                   and all(s[i][i]<=t[i][i] for s,t in zip(parts,parts[1:])) for i in IDS)
        seen=set()
        for j,(subset,d,q,vv) in enumerate(choices(name,parts,full)):
            if j in BOTH:
                r=old[group,task,name,'single' if j==0 else 'average']
                assert (d if name!='all' else None)==r['depth']
                assert layers==r['layers']
            counters[group,name,'calls']+=1
            if d is None:
                counters[group,name,'direct']+=1
            elif d not in seen:
                positive(parts[d])
                positive(sweep.combine([(1,full),(-1,parts[d])]))
                seen.add(d)
                counters[group,name,'positive blocks']+=2
        plans[group,name,layers]+=1
    for key,value in sorted(counters.items()):
        print(*key,value)
    for key,value in sorted(plans.items()):
        print(*key,'panels',value,'proper menu width',1 if key[1]=='all' else key[2])


if __name__=='__main__':
    assert __debug__
    check()
