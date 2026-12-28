"""Check complete replay receipts without loading numerical libraries or any panels."""
import collections, hashlib, json, math, struct, sys
from pathlib import Path
from statistics import median

D,M,N = 896,16,248
low,high = 1000000,1500000
audit=Path('artifacts/tc-decision-sprint/c-matched-audit.jsonl')
pins={a['source']['file']:a for a in map(json.loads,audit.read_text().splitlines())}
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def typed(rows,d,fmt):
    h=hashlib.sha256()
    for items in rows:
        r=[0]*d
        for i,v in items:
            r[i]=v
        h.update(struct.pack('<'+str(d)+fmt,*r))
    return h.hexdigest()

def weights(q):
    return [(1,-1,3,-3,5,-5)[i%6] if not q else (0,0,2,-2,2,-2)[i%6] for i in range(M)]

def direct(q,pre=False):
    items=[[(0,3 if q else 6)]+([] if pre else [(D-1,v)]) for v in weights(q)]
    return typed(items,D-int(pre),'b' if q else 'f')

def coupled(w,q,pre=False):
    j=D-w
    items=[[(j-1,s*(3 if q else 169))]+([] if pre else [(j,s*(2 if q else 180))]) for s in [1,-1]*(M//2)]
    return typed(items,j if pre else D,'b' if q else 'f')

def explain(w):
    p=D-w
    cells=sum(j+1 for j in range(p,D))
    updates=sum(i+1 for j in range(p,D) for i in range(p,j))
    counts=dict(input_lifts=(N+M)*D,prefix_codes=M*p,energy_terms=N*D,gram_terms=N*cells,gram_scales=cells,
                update_muls=2*updates,update_divisions=updates,weight_muls=M*D,residual_muls=M*(D-1),
                contraction_terms=M*sum(range(p,D)),score_muls=2*M*w,round_divisions=M*w)
    return counts

ns=collections.Counter()
summ=collections.defaultdict(list)
hlibs=set()
sources=set()
seen=[]
def series(batch,kind,act,weight,ref,stop,prefix,widths):
    assert batch['activation_sha256']==act and batch['reference_sha256']==ref and batch['weight_sha256']==weight
    expected = []
    for keep in widths:
        w=max(keep,D-stop)
        caps=[low,high] if w>2 else [low]
        expected.extend((keep,c) for c in caps)
    assert len(expected)==len(batch['cases'])
    for c,(keep,cap) in zip(batch['cases'],expected,strict=True):
        l=c['ledger']
        cut=min(stop,D-keep)
        w=D-cut
        status=('cap_stop' if w>2 and cap==low else 'repaired' if w else 'complete')
        assert (l['n'],l['m'],l['d'])==(N,M,D)
        assert (l['withheld'],l['cap'],l['common_cut'],l['sweep_stop'])==(keep,cap,cut,stop)
        assert l['status']==status and l['unresolved_codes']==M*(D-stop)
        assert l['repeated_codes']==(M*(stop-cut) if status=='repaired' else 0)
        assert l['withheld_certified_codes']==M*(stop-cut)
        assert l['repaired_codes']==(M*w if status=='repaired' else 0)
        assert l['certified_prefix_sha256']==prefix
        assert l['returned_sha256']==(None if status=='cap_stop' else ref)
        assert l['legacy_estimate']==M*w*N*N*(N+w)
        assert l['native']
        q=l['solver']
        if w:
            terms=explain(w)
            assert q['work']==sum(terms.values()) and q['counts']==terms and q['width']==w
            assert q['legacy_estimate']==l['legacy_estimate']
            assert q['cut']==cut and (q['work']<=cap)==(status=='repaired')
            if status=='repaired':
                assert q['cap']==cap and 0<q['minor_bit_bound']<=32768
                if kind=='coupled':
                    assert (q['x_shift'],q['raw_shift'])==(0,0)
                    assert q['minor_bit_bound']==w*((1+50*D)*4480).bit_length()
                    b=q['bit_lengths']
                    e=4480
                    h=e+50*D
                    expected_bits=dict(activation=7,energy=e.bit_length(),gram=(3*50*D).bit_length(),
                       pivot=(h*e**(w-1)).bit_length(),weight=8,score_num=(450*h*e**(w-1)).bit_length(),
                       score_den=(180*h*e**(w-1)).bit_length(),
                       update_num=(0 if w==1 else (3*50*D*e**(2*w-3)).bit_length()))
                    assert b==expected_bits,(b,expected_bits)
            else:
                assert 'bit_lengths' not in q
        else:
            assert q is None
        assert len(c['samples_ms'])==3 and c['validation_ms']>0
        for v in c['samples_ms']:
            assert all(0<=v[k]<5000 for k in ('first','proposal','sweep','repair','total'))
            assert math.isclose(v['total'],v['first']+v['proposal']+v['sweep']+v['repair'],abs_tol=1e-8)
        for k,v in c['median_ms'].items():
            assert median(s[k] for s in c['samples_ms'])==v
        ns[status]+=1
        ns['repeated']+=l['repeated_codes']
        ns['repaired_codes']+=l['repaired_codes']
        ns['returned_codes']+=0 if status=='cap_stop' else M*D
        ns['certified']+=M*stop
        ns['timed_samples']+=3
        summ[(kind,w,status)].append((c['median_ms']['total'],c['median_ms']['repair']))

def check_small(r):
    assert r['repeats']==1 and r['tiny']
    assert set(r['forced'])=={'1','2','3','4','zero_error'}
    for k,f in r['forced'].items():
        w=int(k) if k.isnumeric() else 4
        j=8-w
        x=[[(j-1,3),(j,1)],[(0,5)],[(1,2)],[(2,1)],[],[]]
        if k=='zero_error':
            raw=[[(0,6),(7,v)] for v in (1,-1,3,-3,5,-5)]
            ref=[[(0,3),(7,z)] for z in (0,0,2,-2,2,-2)]
            j=7
        else:
            raw=[[(j-1,s*169),(j,s*180)] for s in (1,-1,1,-1)]
            ref=[[(j-1,s*3),(j,s*2)] for s in (1,-1,1,-1)]
        assert f['activation_sha256']==typed(x,8,'f')
        assert f['weight_sha256']==typed(raw,8,'f')
        assert f['reference_sha256']==typed(ref,8,'b')
        assert len(f['cases'])==1
        c=f['cases'][0]
        l=c['ledger']
        assert l['returned_sha256']==f['reference_sha256']
        assert l['certified_prefix_sha256']==typed([[row[0]] for row in ref],j,'b')
        assert l['common_cut']==l['sweep_stop']==j and l['status']=='repaired'
        assert l['repaired_codes']==l['unresolved_codes']==len(raw)*(8-j)
        assert l['repeated_codes']==l['withheld']==l['withheld_certified_codes']==0
        assert l['solver']['work']==[312,414,520,624,392][int(k)-1 if k.isnumeric() else 4]
        assert [c['median_ms']]==c['samples_ms']
        m=c['median_ms']
        assert math.isclose(m['total'],sum(m[z] for z in ('first','proposal','sweep','repair')),abs_tol=1e-8)
    print('5 tiny configurations passed')

paths=[audit.parent/('c-tail-'+name) for name in ('small.json','forced.json','pinned.jsonl')] if len(sys.argv)==1 else sys.argv[1:]
for path in paths:
    for r in map(json.loads,Path(path).read_text().splitlines()):
        hlibs.add(r['library_sha256'])
        sources.add(r['sources']['replay_tc_c2_tail.py'])
        assert r['budget']==low and r['raised_budget']==high and r['workers']==r['warmup']==1
        assert r['timeout_seconds']==5
        for f,h in r['sources'].items():
            assert h==sha(Path('scripts',f)),(f,h)
        if r.get('tiny'):
            check_small(r)
            continue
        assert r['repeats']==3
        if 'forced' in r:
            assert not r['tiny']
            for w in range(1,5):
                rows=[[(D-w-1,3),(D-w,1)]]+[[(i,v)] for i,v in enumerate([66,10,3,2,1])]+[[]]*(N-6)
                series(r['forced'][str(w)],'coupled',typed(rows,D,'f'),coupled(w,False),coupled(w,True),
                       D-w,coupled(w,True,True),[0])
        else:
            name=r['source']['file']
            seen.append(name)
            pin=pins[name]
            assert r['audit_sha256']==sha(audit)
            assert pin['source']==r['source'] and pin['script_sha256']==sha(Path('scripts/audit_tc_c2_directional.py'))
            assert pin['complete'] and pin['certified_codes']==M*D and pin['prefix_lengths']==[D]*M
            nat=r['original']
            act=nat['activation_sha256']
            ref=pin['codes_sha256']
            series(nat,'panel',act,nat['weight_sha256'],ref,D,ref,[0,1,2,3])
            series(r['injected'],'injected',act,direct(False),direct(True),D-1,direct(True,True),[0])
print('libs',hlibs)
print('drivers',sources)
print('panels',len(seen),sorted(seen)==sorted(pins))
print(dict(ns))
for k,values in sorted(summ.items()):
    print(*k,len(values),[round(median(v),5) for v in zip(*values)])
if len(sys.argv)==1:
    assert sorted(seen)==sorted(pins) and len(seen)==4
    assert len(hlibs)==len(sources)==1
    assert ns==dict(repaired=20,repeated=384,repaired_codes=608,returned_codes=344064,
                    certified=429744,timed_samples=90,cap_stop=6,complete=4)
