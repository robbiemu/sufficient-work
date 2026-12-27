"""One query at a time. Evaluate stopping paths from public prefixes only."""
from collections import Counter
from pathlib import Path
import gzip
import json
import sys
from strict import X, decide, full
import ledger
from bank import banks,choices,dots,query,IDS,sweep
from intervals import THRESHOLDS
from encoder import encode

ALL=(1<<64)-1


def setup(parts,g):
    return [[encode(p[i][i],g[i][i]-p[i][i],3) for p in parts] for i in IDS]


def no_record(visible,energies,q,t):
    # A missing tail of arbitrary length has limiting key + or - its query norm.
    masks=[]
    for rows,power in zip(visible,energies):
        unresolved=0
        for i,(a,d) in enumerate(rows):
            b=decide(a,d,q-power,q,t)
            if b is None:
                unresolved|=1<<i
            else:
                assert b==(t<0) or (t==0 and power==q)
        masks.append(unresolved)
    return masks


def paid_records(visible,energies,q,words):
    latest,all_open=ALL,ALL
    current=[]
    combined=[]
    for j,rows in enumerate(visible):
        powers=[y-x for x,y in zip(energies[j:],energies[j+1:]+[q])]
        assert min(powers)>0
        for i,(a,d) in enumerate(rows):
            bit=1<<i
            if latest&bit:
                v=decide(a,d,q-energies[j],q,1,4,3,words[i][j])
                if v is not None:
                    latest^=bit
                    current.append((j,i,v))
            if all_open&bit:
                lengths=[r[i][1] for r in visible[:j+1]]
                b,necessary=ledger.decide(a,lengths,powers,q,words[i])
                if b is not None:
                    all_open^=bit
                    combined.append((j,i,b))
                else:
                    assert necessary,'inconclusive sign or invalid ledger'
        assert not all_open&~latest
    return current,combined


def collapse(steps,l,ref):
    ms=[ALL]*l
    for j,i,v in steps:
        assert bool(ref&(1<<i))==v
        ms[j]^=1<<i
    for j in range(1,l):
        ms[j]&=ms[j-1]
    return ms


def run():
    before=sweep.load(X/'cutoff/masks.json.gz')
    pool={(r['group'],r['task']):r for r in before['banks'] if r['name']=='suffix'}
    for group,task,name,layers,parts,g in banks():
        if name!='suffix':
            continue
        study=pool[group,task]
        assert layers==len(parts)==study['layers']
        words=setup(parts,g)
        batch=[]
        for k,(subset,d90,q,vv) in enumerate(choices(name,parts,g)):
            energies=[query(p,subset) for p in parts]
            assert all(a<b for a,b in zip(energies,energies[1:]+[q]))
            visible=[list(zip(dots(p,subset),[p[i][i] for i in IDS])) for p in parts]
            raw=[no_record(visible,energies,q,t) for t in THRESHOLDS]
            curr,ledger_steps=paid_records(visible,energies,q,words)
            # Review the decisions and information lower certificates only now.
            answers=dots(g,subset)
            previous=study['rows'][k]
            assert d90==previous['d']
            eligible=[]
            for t,masks,ref,old in zip(THRESHOLDS,raw,previous['truth'],previous['amb'][0]):
                assert ref==sum(1<<i for i in IDS if full(answers[i],g[i][i],q,t))
                assert masks[d90]==old
                assert all(not y&~x for x,y in zip(masks,masks[1:]))
                assert all(not ((ref if t>=0 else (ALL^ref))&~s) for s in masks)
                first=next((j for j,p in enumerate(energies) if 16*(q-p)<=t*t*q),layers)
                assert all(s==ALL for s in masks[:first])
                eligible.append(first)
            local=collapse(curr,layers,previous['truth'][0])
            menu=collapse(ledger_steps,layers,previous['truth'][0])
            assert not local[d90]&~previous['amb'][3][0]
            assert all(not b&~a and not c&~b for a,b,c in zip(raw[0],local,menu))
            batch.append(dict(plain=raw,local=local,menu=menu,eligible=eligible,d90=d90))
        yield dict(group=group,task=task,layers=layers,batch=batch)


if __name__=='__main__':
    assert __debug__
    raw=json.dumps(list(run()),sort_keys=True,separators=(',',':')).encode()
    sys.stdout.buffer.write(raw if '--raw' in sys.argv else gzip.compress(raw,mtime=0))
