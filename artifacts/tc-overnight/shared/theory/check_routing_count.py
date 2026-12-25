"""Small support, common-kernel and example regressions. No source data."""
from fractions import Fraction as F
from itertools import combinations
from random import Random

from routing_count import realize, screen


def brute(rows,k):
    big = sorted(set(tuple(sorted(row)) for row in rows if len(row)>k))
    small = [row for row in rows if len(row)<=k]
    ok = spare = True
    for s in range(1,len(big)+1):
        for part in combinations(big,s):
            free = len(set().union(*part))-sum(len(row)-k for row in part)
            ok &= free>=k
            spare &= free>=k+(s>1)
    spare &= all(len(set(t)&set(u))<k for t in small for u in big)
    return ok,spare


def test_counts():
    count = [0,0,0]
    for k,n in [(1,4),(2,5),(3,6)]:
        candidates = list(combinations(range(n),k+1))
        for size in (1,2,3):
            for rows in combinations(candidates,size):
                answer = screen(rows,k)
                assert (answer["count"],answer["spare"])==brute(rows,k)
                count[answer["count"]+answer["spare"]] += 1
    rng = Random(9021)
    for _ in range(300):
        k = rng.randint(1,5)
        n = 4+k
        rows = [rng.sample(range(n),rng.randint(1,n)) for _ in range(rng.randint(1,8))]
        answer = screen(rows,k)
        assert (answer["count"],answer["spare"])==brute(rows,k)
        count[answer["count"]+answer["spare"]] += 1
    assert not screen([(0,1,2),(0,1)],2)["spare"]
    print("supports fail, tight, spare",count)


def test_cycle():
    sets = [(0,1,3),(1,2,4),(2,0,5)]
    assert screen(sets,2)["spare"]
    for j in range(21):
        # Ratio of the second-only vector to the second first-task vector
        # is varied separately. Its positive scaling is immaterial to assembly.
        x = F(j,20)
        z = [[1,0,0],[0,1,1+x]]
        assert realize(6,2,[(s,z) for s in sets],[]) is not None
        p = 1/(1+x*x)
        first = 3*x*x*p
        second = 3*(1-x)**2*p
        assert (1-2*first/3)**2+(1-second/3)**2==1
        if x!=1:
            lam = x/(1-x*x)
            eigen = 1+lam+lam*x
            assert lam+lam*x==eigen*x and 1+2*lam-eigen<=F(1,2)
            assert first+lam*second==3*(1+2*lam-eigen)
        else:
            assert second==0 and first==F(3,2)
    print("cycle, exact prices and endpoints",21)


def test_assembly():
    # Inconsistency after losing one slot, including explicit changed targets.
    a,b = (0,1,2,3),(0,1,2,4)
    assert not screen([a,b],2)["count"]
    assert not screen((iter(c) for c in (a,b)),2)["count"]
    z = [[1,0,0,0],[0,1,0,0]]
    w = [[0,0,1,0],[1,0,0,0]]
    # The note's second class has rank one. Here both classes have full rank.
    assert realize(5,2,[(a,z),(b,w)],[]) is None
    assert realize(5,2,iter([(a,z),(b,w)]),[]) is None
    assert realize(2,2,[],iter([(0,1)]))==realize(2,2,[],[(0,1)])
    assert realize(4,2,[(iter(a),map(iter,z))],[])==realize(4,2,[(a,z)],[])
    assert realize(5,2,[(a,z),(b,z)],[]) is not None
    assert realize(3,2,[],[(0,1),(1,2),(2,0)]) is not None
    assert realize(3,4,[],[(0,1),(1,2),(2,0)]) is not None
    # A target small set loses rank even though both large classes fit.
    assert realize(4,2,[(a,z)],[(1,2)]) is None
    print("compatibility, forced and free small rows verified")


def test_tight():
    for k in range(1,7):
        a = tuple(range(k+2))
        b = (*range(k),k+2)
        answer = screen([a,b],k)
        assert answer["count"] and not answer["spare"] and answer["excess"]==k
        z = [[int(i==j) for j in range(k+2)] for i in range(k-1)]
        y = [[int(i==j) for j in range(k+1)] for i in range(k-1)]
        y.append([0]*(k-1)+[1,1])
        for sign in (-1,0,1):
            v = z+[[0]*(k-1)+[sign,1+sign,3-sign]]
            ans = realize(k+3,k,[(a,v),(b,y)],[])
            assert (ans is not None)==(sign!=0)
    for price in (F(1,4),F(1,3),F(5,12)):
        aa,bb,cc = 2+price,1-3*price,1+9*price
        assert cc>aa and ((bb>0)-(bb<0))==((price<F(1,3))-(price>F(1,3)))
        if bb==0:
            assert aa==F(7,3) and cc==4 and aa==2+price*1
    print("tight crossing, widths 1 through 6 verified")


if __name__=="__main__":
    test_counts()
    test_cycle()
    test_assembly()
    test_tight()
