"""Finite decisions. See levels.md."""
from collections import Counter, defaultdict
from itertools import combinations
from functools import reduce
from operator import xor
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'joint-search'))
from packed import Slots

class Field:
    def __init__(self,q):
        self.q=q
        self.points=range(q)
        self.chi=[-1]*q
        for x in range(1,q): self.chi[x*x%q]=1
        self.chi[0]=0
        mask=sum((self.chi[j]!=1)<<j for j in range(q))
        self.positive_mask=(1<<(q+1))-1
        self.rows=[((mask<<i)&((1<<q)-1))|(mask>>(q-i)) for i in range(q)]+[0]

    def T(self,a,b):
        if a==b: return 0
        if a==self.q:return 1
        if b==self.q:return -1
        return self.chi[b-a]

    def W(self,ls):
        return self.q+1-2*reduce(xor,(self.rows[i] for i in ls)).bit_count()

    def cell(self,ls):
        positive=self.positive_mask
        for i in ls:positive &= ~self.rows[i]
        return positive.bit_count()

    def normalizer(self,marks):
        a,b,c=marks[:3]
        if self.T(a,b)*self.T(a,c)*self.T(b,c)<0:b,c=c,b
        q=self.q
        def homogeneous(x):return (1,0) if x==q else (x,1)
        A,B,C=map(homogeneous,(a,b,c))
        ca=C[0]*A[1]-C[1]*A[0]
        cb=C[0]*B[1]-C[1]*B[0]
        f=tuple(x%q for x in (ca*B[1],-ca*B[0],cb*A[1],-cb*A[0]))
        assert self.chi[(f[0]*f[3]-f[1]*f[2])%q]==1
        return f

    def image(self,f,x):
        a,b,c,d=f
        u,v=(a,c) if x==self.q else (a*x+b,c*x+d)
        return self.q if v%self.q==0 else u*pow(v,-1,self.q)%self.q

    def normalize(self,ls):
        f=self.normalizer(ls)
        return tuple(self.image(f,x) for x in ls)

    def direct(self,ls,cap):
        goal=self.normalize(ls)
        active=[goal[:3]]
        for j,w in enumerate(goal[3:],3):
            constraints=[]
            for r in range(4,min(j+1,cap)+1,2):
                for I in combinations(range(j),r-1):
                    constraints.append((I,self.W([goal[i] for i in I]+[w])))
            def passes(y,z):
                if z in y:return False
                if any(self.T(t,z)!=self.T(goal[i],w) for i,t in enumerate(y)):return False
                return all(self.W([y[i] for i in I]+[z])==t for I,t in constraints)
            active=[y+(z,) for y in active for z in self.points if passes(y,z)]
        assert goal in active
        return active


def transport(slots,values,matrices):
    q=slots.q
    params=[]
    for a,b,c,d in matrices:
        if c%q:
            inv=pow(c,-1,q)
            params.append((d*inv%q,True,(b*c-a*d)*inv*inv%q,a*inv%q))
        else:
            inv=pow(d,-1,q)
            params.append((0,False,a*inv%q,b*inv%q))
    before,flip,scale,offset=zip(*params)
    values=slots.push(values,before)
    selector=slots.control(flip)
    reciprocal=slots.reciprocal(values,1)
    values=[a+selector*(b-a) for a,b in zip(values,reciprocal)]
    return slots.affine(values,scale,offset)


def larger_mask(slots,table,positions,stats):
    field=slots.core
    by_key=defaultdict(int)
    widths=Counter()
    matrices=[]
    for row,e in zip(slots.rows,slots.E):
        old=tuple(row[j] for j in positions)
        by_key[field.normalize(old)]+=e
        widths[field.normalize(old)]+=1
        a,b,c,d=field.normalizer(old)
        matrices.append((d,-b,-c,a))
    stats['largest_group']=max(stats['largest_group'],max(widths.values()))
    values=[0]*(field.q+1)
    for record in table:
        values[record[-1]]+=by_key.get(record[:-1],0)
    stats['lookups']+=1
    stats['slots']+=len(slots.rows)
    return transport(slots,values,matrices)


def packed_listing(field,prefixes,tests,stats):
    def build(rows):
        slots=Slots(field,rows)
        result=[1]*field.q
        for positions,table in tests:
            mask=larger_mask(slots,table,positions,stats)
            result=[a*b for a,b in zip(result,mask)]
        return slots,result
    slots,pred=build(prefixes)
    counts=slots.read(sum(pred))
    jobs=[(i,t) for i,n in enumerate(counts) for t in range(1,n+1)]
    if not jobs:return []
    slots,pred=build([prefixes[i] for i,_ in jobs])
    lo=[0]*len(jobs)
    hi=[field.q-1]*len(jobs)
    while lo!=hi:
        middle=[(a+b)//2 for a,b in zip(lo,hi)]
        for j,n in enumerate(slots.prefix_counts(pred,middle)):
            if n<jobs[j][1]:lo[j]=middle[j]+1
            else:hi[j]=middle[j]
    return [prefixes[i]+(z,) for (i,_),z in zip(jobs,lo)]


def order(field,tables,size):
    links={ (U,x):set() for U,T in tables.items() if len(U)==size-1 for x in T }
    edges={}
    for U,T in tables.items():
        if len(U)!=size:continue
        for x in T:
            e=(U,x)
            edges[e]=[(U[:j]+U[j+1:],field.normalize(x[:j]+x[j+1:])) for j in range(size)]
            for v in edges[e]: links[v].add(e)
    loads=[]
    while links:
        first=min(links,key=lambda v:len(links[v]))
        batch=set(links[first])
        loads.append(len(batch))
        for e in batch:
            for v in edges[e]:links[v].remove(e)
        del links[first]
    return loads


def panel(q,physical):
    f=Field(q)
    K=len(physical)
    assert physical[0]==q and len(set(physical))==K
    stats=Counter()
    exact={}
    tested={}
    for r in range(4,K+1):
        for U in combinations(range(K),r):
            target=tuple(physical[i] for i in U)
            cap=4 if r<=6 else 6 if r<=8 else 8
            tests=f.direct(target,cap)
            full=f.direct(target,r) if r>cap and r%2==0 else tests
            if r>=6:
                all_masks=[]
                for I in combinations(range(r-1),cap-1):
                    V=tuple(U[i] for i in I)+(U[-1],)
                    all_masks.append((I,exact[V]))
                got=packed_listing(f,exact[U[:-1]],all_masks,stats)
                assert sorted(tests)==sorted(got),(q,U,tests,got)
            exact[U]=full
            tested[U]=tests
    b6=order(f,tested,6)
    b7=order(f,exact,7)
    count=lambda T,r:sum(len(v) for U,v in T.items() if len(U)==r)
    assert sum(b6)==count(tested,6)
    assert sum(b7)==count(exact,7)
    assert count(tested,8)<=sum(x*(x-1)//2 for x in b7)
    assert count(tested,8)<=sum(x*(x-1)*(x-2)//6 for x in b6)
    counts=[count(tested,r) for r in range(4,K+1)]
    print('panel',q,counts,'d6,d7',max(b6),max(b7),'six max',max(len(v) for U,v in exact.items() if len(U)==6),dict(stats))


def repeated_keys():
    # Old anchor witnesses in joint-search/controls.txt, independently recounted.
    f=Field(4091)
    stats=Counter()
    for anchors,expected,difference in [((115,864,2645,3644),2,0),((248,425,991,1036),1,3)]:
        old=(f.q,*anchors)
        assert all(f.T(x,0)==f.T(x,1) for x in old)
        for T in combinations(old,3):assert f.W((*T,0))==f.W((*T,1))
        assert f.cell(old+(0,))-f.cell(old+(1,))==difference
        assert f.W(old+(0,))-f.W(old+(1,))==32*difference
        direct=[z for z in f.points if z not in old and
                all(f.T(x,0)==f.T(x,z) for x in old) and
                all(f.W((*T,0))==f.W((*T,z)) for r in (3,5) for T in combinations(old,r))]
        assert len(direct)==expected
        table=[f.normalize(old+(z,)) for z in direct]
        base=f.normalize(old)
        # Two different square projectivities keep the original infinity, two move it.
        frames=[(1,0,0,1),(1,17,0,1),(0,-1,1,0),(37,-1,1,0)]
        prefixes=[tuple(f.image(m,x) for x in base) for m in frames]
        # All actual new labels stay finite since the four frames move infinity only from
        # an already occupied anchor. The last prefix exercises a missing table key.
        prefixes.append(base[:-1]+(next(z for z in f.points if z not in base),))
        result=packed_listing(f,prefixes,[(tuple(range(5)),table)],stats)
        desired=[tuple(f.image(m,x) for x in record) for m in frames for record in table]
        assert sorted(result)==sorted(desired)
        print('full marginal',anchors,'W6 difference',32*difference,'extensions',direct,'emitted',len(result))
    print('repeated keys',dict(stats))


if __name__=='__main__':
    for p in [(7,0,1,2,3,4,5,6),(11,0,1,3,4,6,7,8,10),(23,0,1,13,19,5,8,3,2),(31,0,1,20,29,27,2,3,4)]:
        panel(p[0],p)
    repeated_keys()
