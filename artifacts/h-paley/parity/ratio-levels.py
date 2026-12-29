"""Check ratio ownership on the fields and tournaments in ratio-levels.md."""
from itertools import combinations,permutations
from collections import Counter,defaultdict
from levels import Field

def ratio(q,x,y):
    u=y*pow(x,-1,q)%q
    v=(y-1)*pow(x-1,-1,q)%q
    return (u,v,v*pow(u,-1,q)%q)

def levels(f):
    out=defaultdict(list)
    for x in range(2,f.q):
        if f.chi[x]==f.chi[x-1]==1:out[f.W((f.q,0,1,x))].append(x)
    return out

def graph(f,xs):
    return {(x,y):ratio(f.q,x,y) for x,y in permutations(xs,2) if f.T(x,y)==1}

def peel(edges,D):
    links=defaultdict(set)
    for e in edges:
        for v in enumerate(edges[e]):links[v].add(e)
    todo=[v for v in links if len(links[v])<=D]
    owned={}
    while todo:
        v=todo.pop()
        for e in tuple(links[v]):
            owned[e]=v
            for u in enumerate(edges[e]):
                links[u].remove(e)
                if len(links[u])==D:todo.append(u)
    assert max(Counter(owned.values()).values(),default=0)<=D
    residual=set(edges).difference(owned)
    assert all(len(links[v])>D for e in residual for v in enumerate(edges[e]))
    return owned,residual

def check_field(q):
    f=Field(q)
    groups=levels(f)
    rows=[]
    for t,A in groups.items():
        e=graph(f,A)
        assert len(e)==len(A)*(len(A)-1)//2
        assert all(f.T(0,x)==f.T(1,x)==1 for p in e.values() for x in p)
        for i,j in combinations(range(3),2):
            assert len({(p[i],p[j]) for p in e.values()})==len(e)
        overlap=max((max(Counter(p[i] for p in e.values()).values(),default=0) for i in range(3)))
        d=0
        while peel(e,d)[1]:d+=1
        rows.append((d,overlap,len(e)))
        if q==191 and t==0:
            assert len(A)==13 and len(e)==78 and len(peel(e,1)[1])==26 and d==2
            print('boundary',q,t,A)
    counts=(q,len(rows),sum(a[2] for a in rows),max(a[1] for a in rows),max(a[0] for a in rows))
    if q==4091:assert counts==(4091,32,20576,9,1)
    print('graph q,lists,edges,max overlap,D',*counts)

def small_certificates():
    f = Field(191)
    edges = graph(f, levels(f)[0])
    assignment = "120000201000010100101211010101002210211121011000110010000200010010101111100200"
    used = {(int(d), edges[e][int(d)]) for e, d in zip(sorted(edges), assignment, strict=True)}
    assert len(used) == len(edges) == 78
    f = Field(1031)
    edges = graph(f, levels(f)[0])
    outer = {12, 40, 45, 48, 54, 160, 529, 730, 751, 947}
    middle = {23, 98, 242, 540, 576, 764, 994}
    witness = [(a, b, c) for a, b, c in edges.values()
               if a in outer and b in middle and c in outer]
    assert len(edges) == 595 and len(witness) == 30
    assert [set(v) for v in zip(*witness)] == [outer, middle, outer]
    print("capacity one certificates", len(used), len(witness), len(outer)*2+len(middle))


def check_tournaments():
    for m in (4,5,6):
        V=list(range(m))
        pairs=list(combinations(V,2))
        for bits in range(1<<len(pairs)):
            out=[set() for _ in V]
            for i,(a,b) in enumerate(pairs):
                if bits>>i&1:a,b=b,a
                out[a].add(b)
            def good(x,y,z):
                return not ((y in out[x])==(z in out[y])==(x in out[z]))
            if m==4:
                assert sum(good(*a) for a in combinations(V,3))>=2
            if m==5:
                a=next(i for i in V if len(out[i])%2==0)
                for group in (out[a],set(V)-{a}-out[a]):
                    assert all(good(a,i,j) for i,j in combinations(group,2))
            if m==6:
                for a in V:
                    if len(out[a]) not in (1,4):
                        group=out[a]
                        other=set(V)-{a}-out[a]
                        if len(group)>3:group,other=other,group
                        if len(group)==3:group,other=other,group
                        if not group:
                            i,j,*rem=other
                        else:
                            i,j=group
                            rem=list(other)
                        break
                else:
                    high=[i for i in V if len(out[i])==4]
                    i=high[0]
                    a=next(v for v in high if v in out[i]) if len(out[i]&set(high)) else None
                    if a is None:
                        a=i
                        i=next(v for v in high if a in out[v])
                    j=next(iter(out[a]&out[i]))
                    rem=list(out[a]-{j})
                assert set((a,i,j,*rem))==set(V)
                assert good(a,i,j) and all(good(a,x,y) for x,y in combinations(rem,2))
        print('tournaments',m,1<<len(pairs))

def anchors_test(anchors):
    # Both examples occur in artifacts/h-paley/joint-search/controls.txt.
    q=4091
    f=Field(q)
    marks=(q,*anchors)
    by_t=levels(f)
    need={}
    assert f.T(0,1)==1 and all(f.T(a,0)==f.T(a,1) for a in marks)
    for U in combinations(marks,3):assert f.W((*U,0))==f.W((*U,1))
    triples=0
    for i,j,l in permutations(marks,3):
        if any(f.T(a,b)*f.T(a,0)*f.T(b,0)<0 for a,b in combinations((i,j,l),2)):
            continue
        triples+=1
        u,v,w,x,y=f.normalize((i,j,l,0,1))
        assert (u,v,w)==(q,0,1)
        t=f.W((q,0,1,x))
        assert x in by_t[t] and y in by_t[t] and f.T(x,y)==1
        if t not in need:
            e=graph(f,by_t[t])
            owned,left=peel(e,1)
            assert not left
            need[t]=owned
        owner,r=need[t][x,y]
        a,b,third=[(i,j,l),(i,l,j),(j,l,i)][owner]
        assert f.normalize((a,b,0,1))==(q,0,1,r)
        # Try every possible missing mark, using the actual two fixed anchors
        # and disputed labels. The designated owner must return just the true one.
        answers=[]
        for z in range(q+1):
            if z in (0,1,a,b):continue
            triple=tuple(z if p==third else p for p in (i,j,l))
            vals=f.normalize((*triple,0,1))
            if vals[:3]==(q,0,1) and need[t].get(vals[-2:])==(owner,r):answers.append(z)
        assert answers==[third]
    assert triples>=5
    print('tie',anchors,'transitive triples',triples,'recovered',triples)

if __name__=='__main__':
    check_tournaments()
    small_certificates()
    for q in (7,11,19,23,31,47,127,191,463,2039,4091,8191):check_field(q)
    anchors_test((115,864,2645,3644))
    anchors_test((248,425,991,1036))
