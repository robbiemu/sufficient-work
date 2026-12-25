"""From checkout root, invoke with Python 3.11 -B."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path.cwd()))
from itertools import product
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
import scripts.exact_tc_t2_bands as test
import scripts.exact_tc_t2_fallback as fallback
assert __debug__
tiny=F(1, 2**60)
eps=F(1,64)
def dot(x,v):
    assert len(x)==len(v)
    return sum(x[i]*v[i] for i in range(len(x)))

@lru_cache(maxsize=None)
def exp_bounds(z):
    # Direct positive Taylor series and exact geometric majorant after term 80.
    m=abs(F(z))
    assert m < 10
    term=s=F(1)
    for n in range(1,81):
        term*=m/n
        s+=term
    top=s+(term*m/81)/(1-m/82)
    lo,hi=(s,top) if z>=0 else (1/top,1/s)
    scale=2**128
    return lo*scale//1, -(-hi*scale//1)
@lru_cache(maxsize=None)
def residual(row,label):
    weights=[exp_bounds(z) for z in row]
    A=sum(a for a,b in weights)
    B=sum(b for a,b in weights)
    return [(F(a,B)-(i==label), F(b,A)-(i==label)) for i,(a,b) in enumerate(weights)]
def independent(a,b,y,t,h):
    lo=hi=F(0)
    for s,r in zip(residual(a,y),residual(b,t),strict=True):
        terms=[h*i*j for i,j in product(s,r)]
        lo+=min(terms); hi+=max(terms)
    assert lo<=hi
    return lo,hi

def check_panel(c,mode='normal'):
    # Anchor and validation vectors have disjoint columns. A free, zero
    # column controls H and a column ranging from -1 to 1 controls Delta.
    m,M={16:(4,F(13,4)),64:(8,F(4))}[c]
    U=set(range(m))
    def row(high):
        return [(M if i in high else 0)-(eps if i%2 else 0) for i in range(c)]
    anchor=row(U)
    if mode=='overfull': anchor[m]=M
    if mode=='broken': anchor[1]-=tiny
    if mode=='empty': anchor=row(set())
    queries=[(row({1}),c-1,(1,)),(row(U),c-2,tuple(range(m)))]
    queries += [(row({0,m}),c-1,None), (row({1}),2,None), (row(set()),c-1,None)]
    for bad in [-eps-tiny, tiny, M-eps-tiny, M+tiny]:
        b=row({0,1}); b[1]=bad
        queries.append((b,c-1,None))
    Q=len(queries)
    v=[((0,)+tuple(int(j==k) for k in range(Q))+(0,1),t) for j,(_,t,_) in enumerate(queries)]
    center=(1,)+(0,)*(Q+2)
    head=tuple((anchor[i],*(b[i] for b,_,_ in queries),(-1 if i==1 else 1),0) for i in range(c))
    tables=tuple(I if mode=='normal' else None for _,_,I in queries)
    base=[
        (F(1,4),1,1),(-F(1,4),-1,1),(F(1,4)-tiny,-tiny,0),
        (-F(1,4)+tiny,tiny,0),(0,1,m),(0,-1,m),
        (F(1,4)+tiny,1,1),(-F(1,4)-tiny,-1,1),(2,1,m),(-2,-1,m),
        (0,0,0),(2,0,c-1), (2,-1,c-1),(0,1,c-2),(0,1,2)]
    if mode!='normal': base=base[:2]+base[-3:]
    rows=[((1,)+(0,)*Q+(z,h),y) for z,h,y in base]
    seen=Counter()
    real=test._dot
    head_ids={id(w) for w in head}
    def count(x,y):
        if id(x) in head_ids: seen['head']+=1
        else: seen['feature']+=1
        return real(x,y)
    test._dot=count
    try:
        trial=test.BandScreen(head,center,v)
        assert trial.tables==tables,(trial.tables,tables)
        results=list(trial.select(rows))
    finally:
        test._dot=real
    assert [(i,j) for i,j,*_ in results]==list(product(range(len(rows)),range(Q)))
    req=Counter(setup_products=c*(Q+1),guards=len(rows),feature_dots=len(rows)*Q)
    candidates,vs={},{}
    for i,j,accept,score in results:
        z,h,y=base[i]
        x,_=rows[i]
        b,t,_=queries[j]
        a=tuple(dot(w,x) for w in head)
        b=tuple(b)
        assert h==dot(x,v[j][0])
        lo,hi=independent(a,b,y,t,h)
        assert type(accept) is bool
        assert (lo>0 if accept else hi<0 if h else lo==hi==0),(i,j,lo,hi)
        branch='ties' if not h else 'same_label' if y==t else 'band' if tables[j] and abs(z)<=F(1,4) else 'exact_scores'
        req[branch]+=1
        if branch=='band':
            assert (lo if accept else -hi)>abs(h)*F(1,400*c)
        if branch=='exact_scores':
            assert isinstance(score,test.SymbolicScore)
            assert score==(a,b,y,t,h)
            assert candidates.setdefault(i,score.a) is score.a
            assert vs.setdefault(j,score.b) is score.b
            L,R=score.bounds(70)
            assert L<=lo<=hi<=R
        else: assert score is None
    req['candidate_products']=c*len(candidates)
    req['rebuild_products']=c*len(vs)
    assert trial.work==req
    assert seen==Counter(head=c*(Q+1+len(candidates)+len(vs)),feature=len(rows)*Q)
    print(c,mode,'pairs',len(results),'band',req['band'],'requests',req['exact_scores'],'F',len(candidates),'V',len(vs),'head',seen['head'])
    return req

counts=Counter()
for c,mode in [(16,'normal'),(64,'normal'),(16,'overfull'),(16,'broken'),(16,'empty')]:
    counts.update(check_panel(c,mode))
print('panel totals',counts)

# A direct family with analytic score -h/4. If u=exp(r), p=(1,1,u,u)/(2+2u)
# and q=(u,1,u,1)/(2+2u), p.q=1/4 and p_1+q_0=1/2.
def tie_checks():
    n=0
    tlog=[]
    saved=fallback._bounds
    def record(a,b,y,t,h,bits):
        tlog.append(bits)
        return saved(a,b,y,t,h,bits)
    fallback._bounds=record
    try:
        for r,h in product((F(1,3),-F(3,5)),(F(2,5),-F(2,5))):
            a,b=(0,0,r,r),(0,-r,0,-r)
            args=(a,b,0,1,h)
            tau=-h/4
            lo,hi=independent(*args)
            assert lo<=tau<=hi
            for step in (-1,0,1):
                cut=tau+step*F(1,2**90)
                tlog.clear()
                assert fallback.exact_decision(*args,cut)==(step<0)
                assert tlog==([] if step==0 else [32,64,128])
                n+=1
        for h in (0,1,-1):
            for t in (0,1):
                for step in (-1,0,1):
                    u=(F(2,7),)*3
                    tau=h*(int(t==0)-F(1,3))
                    assert fallback.exact_decision(u,u,0,t,h,tau+step*F(1,2**90))==(step<0)
                    n+=1
        # C=1 and C=2 plus a repeated batch. Each C=2 call must reread the one query.
        one=test.BandScreen(((3,),),(-1,),[((2,),0)])
        assert list(one.select([((h,),0) for h in (-1,0,1)]))==[(i,0,False,None) for i in range(3)]
        two=test.BandScreen(((0,0),(0,-900)),(1,0),[((1,1),0)])
        for _ in range(2):
            answers=list(two.select([((h,0),1) for h in (-1,0,1)]))
            assert [r[2] for r in answers]==[True,False,False]
        assert two.work==Counter(setup_products=4,guards=6,feature_dots=6,ties=2,exact_scores=4,candidate_products=8,rebuild_products=4)
        # For matching labels and uniform p the residual product equals
        # exp(-900)/(1+exp(-900)), strictly positive although the initial lower endpoint equals zero.
        for h in (-1,1):
            args=((0,0),(0,-900),0,0,h)
            lo,hi=fallback.score_bounds(*args,32)
            assert (lo==0<hi) if h>0 else (lo<0==hi)
            assert fallback.exact_decision(*args,0)==(h>0)
            n+=1
    finally:
        fallback._bounds=saved
    print('fallback analytic boundaries',n,'single-class and two-batch selector cases',9)
tie_checks()

def examples():
    # Reconstruct both published 145-candidate panels without calling their script.
    Q,J=2,({0,1},{1,2})
    a=tuple(F(13,4)*(i<3)-F(i,1024) for i in range(16))
    b=tuple(tuple(F(13,4)*(i in j)-F(i,1024) for i in range(16)) for j in J)
    head=tuple((a[i],b[0][i]-a[i],b[1][i]-a[i],1-2*(i<2),0) for i in range(16))
    anchor=(1,0,0,0,0)
    vs=[((1,1,0,0,1),15),((1,0,1,0,1),15)]
    for distinct in (False,True):
        cases=[]
        for n,(y,z,h) in enumerate(product(range(16),(-F(1,4),0,F(1,4)),(-1,0,1))):
            if distinct: z=F(2*n-143,572)
            cases.append(((1,0,0,z,h-1),y))
        cases.append(((1,0,0,2,0),2))
        selectors=test.BandScreen(head,anchor,vs)
        truth=[]
        all_logits=set()
        for i,j,accept,score in selectors.select(cases):
            x,y=cases[i]
            ax=tuple(dot(w,x) for w in head)
            all_logits.add(ax)
            H=x[4]+1
            L,U=independent(ax,b[j],y,15,H)
            assert (L>F(1,512*16) if accept else U<0 if H else L==U==0)
            if i==144: assert score==(ax,b[j],y,15,H) and not accept
            else:
                assert score is None
                if H: assert (L if accept else -U)>F(1,400*16)
            truth.append(accept)
        assert sum(truth)==96 and len(truth)==290
        assert len(all_logits)==(145 if distinct else 4)
        assert selectors.work==Counter(setup_products=48,guards=145,feature_dots=290,ties=96,same_label=12,band=180,exact_scores=2,candidate_products=16,rebuild_products=32)
        print('published panel distinct logit vectors',len(all_logits),'acceptances',sum(truth),'products',sum(n for k,n in selectors.work.items() if k.endswith('_products')))
examples()

def direct_exp():
    n=0
    for x in {0,tiny,1-tiny,1,1+tiny,2,2-tiny,2+tiny,F(7,3),F(17,5),F(9,2),5,8,9}:
        for bits in (1,2,3,4,5,8,12,24,63,95):
            a,b=fallback._exp_neg(x,bits)
            l,u=exp_bounds(-x)
            assert 0<=b-a<=2
            assert a*2**128<=l*2**bits<=u*2**bits<=b*2**128
            n+=1
    print('exponential checks',n)
direct_exp()
def malformed():
    head=[[1],[0],[2]]
    anchor=[1]
    vals=[([1],1)]
    s=test.BandScreen(head,anchor,vals)
    row=((1,),0)
    first=list(s.select([row]))
    head[0][0]=111; anchor[0]=-1; vals[0][0][0]=-1
    assert list(s.select([row]))==first
    bad=[((True,),1),((1.5,),1),((1,),True),((1,),-1),((1,),3),((1,0),1),((),1)]
    for row in bad:
        try:
            list(s.select([row]))
            raise AssertionError('malformed row accepted')
        except (ValueError,TypeError): pass
    print('rejected malformed', len(bad),'frozen list input verified')
malformed()
