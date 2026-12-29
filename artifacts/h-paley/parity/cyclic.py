"""Verify the ratio table without a character-sum lookup. Use cyclic shifts of g,h."""
import sys
from collections import Counter,defaultdict
from itertools import combinations
from math import prod
from pathlib import Path

stored=defaultdict(dict)
for line in Path(__file__).with_name('supported.txt').read_text().splitlines():
    vals=list(map(int,line.split()))
    stored[vals[0]][vals[1]]=vals

def run(p):
    m=(p-1)//2
    D={i*i%p for i in range(1,m+1)}
    for c in sorted(D):
        powers=[1]
        while powers[-1]*c%p!=1:
            powers.append(powers[-1]*c%p)
        if len(powers)==m: break
    assert set(powers)==D
    def rot(v,k): return (v >> (m-k)) | ((v << k) & ((1<<m)-1))
    def word(f): return sum(1<<i for i,x in enumerate(powers) if f(x)%p not in D)
    g=word(lambda x:x+1)
    h=word(lambda x:x-1)
    G=[rot(g,i) for i in range(m)]
    H=[rot(h,i) for i in range(m)]
    def corr(v):return m-2*v.bit_count()
    assert corr(g)==corr(h)==-1
    pos=[]
    lists=defaultdict(list)
    for i,x in enumerate(powers):
        if i:
            assert corr(g^G[i])+corr(h^H[i])==-2
            assert (G[i]&1)==((g>>i)&1)
            assert (H[i]&1)!=((h>>i)&1)
        if x-1 in D:
            pos.append(i)
            lists[2*(1+corr(h^H[i]))].append(x)
    # S[i] marks every j such that the triple (1,c^i,c^j) passes the g test.
    S=[0]*m
    for i in range(1,m):
        lhs=G[i]^g
        for j in range(i+1,m):
            if corr(lhs^G[j])==-1:
                S[i]|=1<<j
                S[j]|=1<<i
    def diff(x,y):return (y-x)%p in D
    def W(rowlabels):
        return 1+sum(prod(1 if (j-r)%p in D else -1 for r in rowlabels if r!=p) for j in range(p))
    if p<=191:
        for i,j in combinations(range(1,m),2):
            s=(1,powers[i],powers[j])
            P=W(s); M=W((0,*s))
            assert P+M==2*(1+corr(h^H[i]^H[j]))
            assert P-M==-2*(1+corr(g^G[i]^G[j]))
            assert (P==M)==bool((S[i]>>j)&1)
    counts={t:[Counter() for _ in range(4)] for t in lists}
    allpairs={t:{(x,y) if diff(x,y) else (y,x) for x,y in combinations(v,2)} for t,v in lists.items()}
    found=defaultdict(dict)
    for i in pos:
        a=powers[i]
        for j in pos:
            b=powers[j]
            if not diff(a,b) or not (S[i]>>j)&1: continue
            x=(b-1)*pow(b-a,-1,p)%p
            y=x*a%p
            t=-1-corr(h^H[i]^H[j])
            allpairs[t].remove((x,y))
            assert b==(y-1)*pow(x-1,-1,p)%p
            assert powers[(j-i)%m]==(y-1)*x*pow((x-1)*y,-1,p)%p
            # Each of the other three triples imposes one rotated mask.
            allowed=S[i]&S[j]&rot(S[(j-i)%m],i)
            w=allowed.bit_count()
            for k in range(min(3,w)+1): counts[t][k][a]+=1
            if p<=191:
                witness={x*(d-a)*pow(d-1,-1,p)%p for k,d in enumerate(powers) if allowed>>k&1}
                direct={d for d in range(2,p) if d not in (x,y) and diff(x,d)==diff(y,d) and
                        all(W((r,s,d,x))==W((r,s,d,y)) for r,s in combinations((p,0,1),2))}
                assert direct==witness
                if p==31 and (x,y)==(2,20):
                    assert witness=={21,27}
                assert W((0,1,x))==t==W((0,1,y))
            found[t][(a,b)]=w
    assert not any(allpairs.values())
    rebuilt={}
    for t,v in lists.items():
        vals=[p,t,len(v),sum(found[t].values())]
        for counter in counts[t]:
            peak=max(counter.values(),default=0)
            vals.extend((sum(counter.values()),peak,min((a for a,w in counter.items() if w==peak),default=0),
                         sum(w**3 for w in counter.values()),sum(w**4 for w in counter.values())))
        rebuilt[t]=vals
    if p in stored: assert rebuilt==stored[p]
    def R(t,j): return sum(prod(range(w-j+1,w+1)) for w in found[t].values() if w>=j)
    tallies=Counter(w for pairs in found.values() for w in pairs.values())
    print(p,'generator',c,'levels',len(rebuilt),'w count',sorted(tallies.items()),
          'R2,R3',*(sum(R(t,j) for t in found) for j in (2,3)),
          'maxima',*(max((R(t,j) for t in found),default=0) for j in (2,3)),flush=True)

    if p == 31:
        assert found[0][(10,19)] == 2
        assert [W((21,27,v)) for v in (2,20)] == [0,-8]


def large():
    r2, r3, ex = {}, {}, set()
    for t, row in stored[524287].items():
        n1, n2, n3 = row[9], row[14], row[19]
        e = row[3]-n1-n2-n3
        assert 0 <= e <= min(1, n3)
        if e:
            ex.add(t)
        r2[t] = 2*n2+4*n3+6*e
        r3[t] = 6*n3+18*e
    assert ex == {s*t for s in (-1, 1) for t in (232, 632, 824, 1112, 1128)}
    for sums, total, high in [(r2, 86286, 1832), (r3, 5052, 102)]:
        assert sum(sums.values()) == total and max(sums.values()) == high
        assert {t for t, v in sums.items() if v == high} == {-232, 232}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks need assertions")
    for p in (7, 11, 19, 23, 31, 43, 59, 67, 71, 103, 127, 191, 1031):
        run(p)
    if "--large" in sys.argv:
        run(4091)
        run(8191)
    large()
