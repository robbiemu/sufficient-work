"""Finite checks for the two support tests and the limiting construction."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb
from random import Random


def forest(rows,k):
    """Union by size on the slot components, after coalescing identical large sets."""
    slots = set().union(*rows)
    parent = {i:i for i in slots}
    size = {i:1 for i in slots}

    def root(i):
        while i!=parent[i]:
            i = parent[i]
        return i

    for row in set(rows):
        if len(row)<=k:
            continue
        first,*rest = row
        for z in rest:
            u,v = root(first),root(z)
            if u==v:
                return False
            if size[u]<size[v]:
                u,v = v,u
            parent[v] = u
            size[u] += size[v]
    return all(len({root(z) for z in row})==len(row) for row in rows if len(row)<=k)


def obstruction(rows,k):
    """Find a genuine independent-anchor path directly, trying all orders."""
    big = sorted({x for x in rows if len(x)>k},key=sorted)
    for end in set(rows):
        for n in range(1,len(big)+1):
            for path in permutations([x for x in big if x!=end],n):
                chain = (end,)+path+(end,)
                contacts = [a&b for a,b in zip(chain,chain[1:])]
                if any(not z for z in contacts):
                    continue
                for seq in product(*contacts):
                    if len(set(seq))!=len(seq):
                        continue
                    # The stated construction only needs one anchor invisible
                    # to the amplifier per set, and k-1 available per link.
                    spare = [row-set(seq) for row in path]
                    if any(len(s)<k-1 or not (s-end) for s in spare):
                        continue
                    if any(a&b for a,b in combinations(spare,2)):
                        continue
                    if any(set(seq)&r!={seq[j],seq[j+1]} for j,r in enumerate(path)):
                        continue
                    return seq
    return None


def graph_tests():
    small = [frozenset(j for j in range(5) if x>>j&1) for x in range(1,32)]
    counts = {}
    for k in (2,3):
        passed = bad = 0
        for n in range(1,4):
            for rows in combinations(small,n):
                ok = forest(rows,k)
                assert ok == (obstruction(rows,k) is None)
                assert ok == forest(rows+rows,k)
                passed += ok
                bad += not ok
        assert passed+bad==sum(comb(31,n) for n in range(1,4))
        counts[k] = (passed,bad)
    print("families on five slots, pass/fail",counts)
    rng = Random(174673)
    for _ in range(2000):
        rows = tuple(frozenset(rng.sample(range(10),rng.randint(1,6))) for _ in range(4))
        k = rng.randint(2,5)
        assert forest(rows,k)==(obstruction(rows,k) is None)
    for k in range(2,7):
        for n in range(1,9):
            path = [frozenset([j,j+1]+list(range(100+10*j,99+10*j+k))) for j in range(n)]
            assert forest(path+[frozenset([0,999])],k)
            assert not forest(path+[frozenset([0,n])],k)
    print("random families 2000, path pairs 40")


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def times(a,v):
    return tuple(dot(row,v) for row in a)


def err(a,b):
    return sum((x-y)**2 for x,y in zip(a,b,strict=True))


def spectral():
    u,w,z = [tuple(F(s,2) for s in v) for v in ((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1))]
    assert all(dot(a,b)==int(a==b) for a,b in product((u,w,z),repeat=2))
    data = {name:tuple(x+sign*y/2 for x,y in zip(u,q,strict=True))
            for name,q,sign in (("a",w,1),("c",w,-1),("b",z,1),("h",z,-1))}
    assert all(t>0 for col in data.values() for t in col)
    good = list(map(frozenset,("acbh","acbh","ced","fb")))
    bad = list(map(frozenset,("acbh","acbh","ced","ad")))
    assert forest(good,2) and not forest(bad,2)
    assert obstruction(good,2) is None and obstruction(bad,2)
    # Calculations in the scaled units. All four S entries have equal mass.
    for p in range(31):
        q = F(p,30)
        a,b = 2*q/(1+q*q),(1-q*q)/(1+q*q)
        assert a*a+b*b==1
        v = tuple(a*x+b*y for x,y in zip(w,z,strict=True))
        weights = tuple(zip(u,v))
        words = {key:(dot(u,col),dot(v,col)) for key,col in data.items()}
        decoded = {key:times(weights,col) for key,col in words.items()}
        first = sum(err(decoded[x],data[x]) for x in "ac")
        second = sum(err(decoded[x],data[x]) for x in "bh")
        price_lower = sum(dot(x,x) for x in data.values())-(4+F(1,2))
        assert first+second==price_lower==F(1,2) and second==a*a/2
        # Complete the extra rows directly via an invertible shared map
        # sending the c word to (1,2), and another matching b and f.
        wx,wy = words["c"]
        assert wx==1
        mat = ((1-wy,1),(2-3*wy,3))
        assert times(mat,words["c"])==(1,2)
        for key,target in (("d",(4,1)),("e",(1,3))):
            h,j = target
            words[key] = (3*h-j,(1-wy)*j-(2-3*wy)*h)
            assert times(mat,words[key])==target
        words["f"] = (0,1)
        by = words["b"][1]
        last = ((2-by,1),(1-2*by,2))
        assert times(last,words["b"])==(2,1) and times(last,words["f"])==(1,2)
    print("spectral witnesses 31, first plus second = 1/2")


def limiting():
    # Rows S, S, other large row, and the final two-slot row.
    sets = ["acbh","acbh","ced","ad"]
    observed = []
    for step in (1,2,4,8,16):
        s = F(step)
        eps = 1/(s*s)
        words = {key:(s,s*(eps if key=="a" else int(key in "be"))) for key in "abcdeh"}
        losses = [0,0]
        for i,row in enumerate(sets):
            # X_i=(i+1)*[[2,1],[1,2]], E=[[2,1],[1,2]].
            P = tuple(tuple(F((i+1)*x) for x in r) for r in ((5,4),(4,5)))
            U = tuple((x/s,y/s*(1 if i!=3 else 1/eps)) for x,y in P)
            assert max(x for r in U for x in r)<=20*s
            for key in row:
                task = int(key not in "ace")
                target = times(P,(1,int(key in "be" or (i==3 and key=="a"))))
                assert min(target)>0
                count = sum(int(k not in "ace")==task for k in row)
                losses[task] += err(times(U,words[key]),target)/(4*count)
        assert losses[1]==0 and losses[0]>0
        observed.append(losses[0]*s**4)
    assert len(set(observed))==1
    print("positive path, first*s^4",observed[0],"second 0")
    # Include a single-slot intersection where the zero-column variant fails.
    rows = [frozenset("abc"),frozenset("ad")]
    assert forest(rows,2) and rows[0]&rows[1] and rows[0]!=rows[1]
    print("zero column boundary checked")


if __name__=="__main__":
    graph_tests()
    spectral()
    limiting()
