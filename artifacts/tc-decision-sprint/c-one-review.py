# Independent audit of a private copy. Run only the four NumPy functions in
# replay_tc_c2_row.py. They have no torch dependencies. Compare results with
# a direct pair expansion and an independent reverse Schur elimination.
import ast, json, hashlib, math, statistics as stats
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from random import Random
import numpy as np
from exact_tc_c2_row import check, screen, summary, interval
script=Path("scripts/replay_tc_c2_row.py")
assert hashlib.sha256(script.read_bytes()).hexdigest()=='64abd55f45ef421c0915711549c09ab0631169e0dcbca54e1329d163b6a71712'
original=ast.parse(script.read_text())
needed={'fixture','check_matrix','read','self_test'}
functions=[node for node in original.body if isinstance(node,ast.FunctionDef) and node.name in needed]
assert len(functions)==4
exec(compile(ast.Module(functions,[]),str(script),'exec'))
record=self_test()
assert record==json.loads(Path('artifacts/tc-decision-sprint/c-row-test.json').read_text())
print('NumPy',np.__version__,'self-test',record)
Q=F
def factor(x):
    d=len(x[0])
    lam=sum((Q(v)**2 for r in x for v in r),Q(0))/(50*d)
    assert lam>0
    a=[[sum(Q(r[i])*r[k] for r in x)+lam*(i==k) for i in range(d)] for k in range(d)]
    slopes=[[] for _ in a]
    for j in reversed(range(d)):
        b=a[j][j]
        assert b>0
        slopes[j]=[-v/b for v in a[j][:j]]
        for k in range(j):
            for i in range(j):
                a[k][i]+=a[k][j]*slopes[j][i]
    return slopes,lam
def sufficient(x,lam):
    d=len(x[0]); cols=list(zip(*x[1:]))
    return all(abs(lam+sum(Q(t)**2 for t in cols[j])-1)+
               sum(abs(Q(row[j])*row[k]) for row in x[1:] for k in range(d) if k!=j)<=Q(1,20)
               for j in range(d))
def q(v):
    return min(range(-3,4),key=lambda i:(abs(i-v),i%2))
def scaled(raw):
    step=max(map(abs,raw))
    step=Q(step)/3 if step else Q(1)
    return [Q(t)/step for t in raw]
def full(slopes,w):
    residual=[]; values=[]; out=[]
    for a,b in zip(slopes,w,strict=True):
        t=b+sum(z*e for z,e in zip(a,residual,strict=True))
        z=q(t)
        values.append(t); out.append(z); residual.append(z-b)
    return out,values
def check_bound(y,w,f,slopes):
    j=len(f)
    z=w[j]+sum(a*b for a,b in zip(slopes[j],f,strict=True))
    s=sum(a*a for a in y[j:])
    v=sum(a*b for a,b in zip(y[:j],f,strict=True))
    f2=sum((a*a for a in f),Q(0))
    a,r=interval(w[j],y[j],s,v,f2,False)
    b,t=interval(w[j],y[j],s,v,f2,True)
    assert (z-a)**2<=r and (z-b)**2<=t
    # Exact containment of the sharp interval in the norm interval.
    m=(a-b)**2
    assert r-t-m>=0 and (r-t-m)**2>=4*t*m
    return (z,a,r,b,t)
passed=failed=positions=0
for row in product((-1,0,1),repeat=3):
    x=[row,[1,0,Q(1,1024)],[Q(-1,1024),1,Q(-1,1024)],[Q(1,1024),Q(-1,1024),1]]
    state=check_matrix(np.array(x,dtype=np.float64))
    y=summary(x)
    assert state.tolist()==y
    slopes,lam=factor(x)
    assert sufficient(x,lam)
    for raw in product(range(-3,4),repeat=3):
        w=scaled(raw)
        truth,vals=full(slopes,w)
        computed=read(state,np.array([raw],dtype=np.float64))
        prefix,visits=screen(y,raw)
        sharp,_=screen(y,raw,True)
        assert prefix==truth[:len(prefix)] and sharp==truth[:len(sharp)]
        assert len(sharp)>=len(prefix)
        if len(prefix)==3:
            assert computed.tolist()==[truth]
            passed+=1
        else:
            assert computed is None
            failed+=1
        for j,z in enumerate(vals):
            f=[a-b for a,b in zip(truth[:j],w[:j])]
            value,a,r,b,t=check_bound(y,w,f,slopes)
            assert value==z
            if j<len(visits):
                assert (a,r)==visits[j]
            positions+=1
print('ternary y x [-3..3]^3 raw, dense discarded block',passed,failed,positions)
# Independent testing of arbitrary nonreachable prefixes, zero/one dimensions,
# bad matrix, saturated codes, rational inputs, and empty discarded samples.
rng=Random(918237)
checks=banks=good=bad=0
for d in range(1,6):
    arrays=[[[Q(1 if k==j else 0) for k in range(d)] for j in range(d)]]
    arrays.clear()
    arrays.append([[Q(7)]*d])
    arrays.append([[Q(1)]*d])
    for k in range(35):
        y=[Q(rng.randrange(-9,10),9) for _ in range(d)]
        discarded=[[Q(j==i)-Q(rng.randrange(-3,4),rng.choice([128,512,2048])) for i in range(d)] for j in range(d)]
        arrays.append([y,*discarded])
    for x in arrays:
        slopes,lam=factor(x)
        ok=sufficient(x,lam) if len(x)>1 else abs(lam-1)<=Q(1,20)
        y=summary(x)
        assert ok==(y is not None)
        good+=int(ok); bad+=int(not ok)
        raw=[[Q(0)]*d]+[[Q(rng.randrange(-40,41),rng.randrange(1,15)) for k in range(d)] for _ in range(4)]
        result,_=check(x,raw)
        banks+=1
        for row, (truth,len1,len2) in zip(raw,result,strict=True):
            w=scaled(row)
            expected,vals=full(slopes,w)
            assert expected==truth
            if ok:
                assert len2>=len1
                for j,z in enumerate(vals):
                    for f in [[q-w[i] for i,q in enumerate(truth[:j])],[rng.randrange(-7,8)-w[i] for i in range(j)]]:
                        check_bound(y,w,f,slopes)
                        checks+=1
            else:
                assert len1==len2==1
print('rational banks, matrix pass, matrix fail, arbitrary and actual positions',banks,good,bad,checks)
def decompose(v):
    sq=[]
    while v:
        k=math.isqrt(v); sq.append(Q(k,512)); v-=k*k
    return sq
x=[[1,1],[1,0]]+[[u,0] for u in decompose(21*128)]+[[0,v] for v in decompose(1975*128)]
_,lam=factor(x)
assert sum(row[0]**2 for row in x[1:])+lam==Q(21,20)
for row,valid in [([0,0],True),([Q(1,512),0],False)]:
    rows=x+[row]
    assert (summary(rows) is not None)==valid
    assert (check_matrix(np.array(rows,dtype=np.float64)) is not None)==valid
print('exact and just-over matrix threshold',len(x),lam)
for sign in [-1,1]:
    x=[[1,0,1],[1,0,Q(sign,64)],[0,1,0],[0,0,1]]
    raw=[125,1500,188]
    slopes,lam=factor(x)
    assert sufficient(x,lam)
    truth,vals=full(slopes,scaled(raw))
    state=check_matrix(np.array(x,dtype=np.float64))
    assert state.tolist()==[1,0,1]
    assert read(state,np.array([raw],dtype=np.float64)) is None
    unchecked=read(state,np.array([raw],dtype=np.float64),False)
    assert unchecked.tolist()==[[0,3,1]]
    assert truth==[0,3,int(sign>0)]
    assert vals[-1]==Q(25974419+100000*sign,52059625)
    assert check(x,[raw])[0]==[(truth,2,2)]
    print('missed guard example',sign,vals[-1],truth,unchecked.tolist())
a=Path('artifacts/tc-decision-sprint')
ncode=nmiss=measurements=0
for rec,expected_d in zip((json.loads(l) for l in (a/"c-row-bench.jsonl").read_text().splitlines()), [63,255,511,1023],strict=True):
    d=rec['d']; m=rec['outputs']
    assert d==expected_d and rec['n']==d+1 and m==16 and rec['seed']==18029 and rec['warmups']==1 and rec['repeats']==5 and rec['threads']==1
    for src,dgst in rec['sources'].items():
        assert hashlib.sha256((Path("scripts")/src).read_bytes()).hexdigest()==dgst
    ncode+=m*d; nmiss+=rec['direct_misses']
    assert rec['direct_misses']==rec['last_ones']
    assert rec['methods']['row']['matrix_test'] and rec['methods']['row']['certified_codes']==d*m and rec['methods']['row']['fallback_codes']==0 and rec['methods']['row']['retained_bytes']==d
    for name,method in rec['methods'].items():
        assert len(method['repeats_ms'])==5
        for measurement in method['repeats_ms']:
            assert abs(sum(v for k,v in measurement.items() if k!='total')-measurement['total'])<1e-10
            measurements+=1
        assert method['median_ms']=={k:stats.median(sample[k] for sample in method['repeats_ms']) for k in method['repeats_ms'][0]}
        if name in ('fd16','adjacent'):
            assert method['shortest']==min(method['prefix'])
            assert method['fallback_codes']==sum(d-min(method['prefix']) for x in method['prefix'] if x<d)
    print('receipt',d,'%.3f'%(rec['methods']['row']['median_ms']['build']),['%.3f'%method['median_ms']['total'] for name,method in rec['methods'].items()],rec['methods']['adjacent']['shortest'],rec['methods']['fd16']['shortest'])
    if d==63:
        x,raw,codes=fixture(d,rec['seed'],rec['outputs'])
        state=check_matrix(x); actual=read(state,raw)
        assert np.array_equal(actual,codes)
        for k,t in [('activations',x),('raw',raw),('codes',actual)]:
            assert hashlib.sha256(t.tobytes()).hexdigest()==rec[k]
        assert int((np.rint(raw/20)!=actual).sum())==rec['direct_misses']
        print('NumPy',np.__version__,'smallest archived bank verified against hashes',actual.shape,rec['direct_misses'])
print('saved measurements,codes,direct misses',measurements,ncode,nmiss)
