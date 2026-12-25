"""Compare the cubic test against rational root isolation in mixture coordinates."""
from itertools import combinations, product
from random import Random

from layer_math import alignment, edge, vertex, reversal, obstruction, schedules
from normalized_ratio import times, minus, square, poly, positive_signs


def reference(u,v,strict):
    # At any interior mixture use weights 1 and x>0. Compare signs and squared magnitudes.
    A,B,P,Q=[poly(a,b) for a,b in zip(u,v,strict=True)]
    D=minus(times(square(P),B),times(square(Q),A))
    def ok(p,q,d):
        if p!=q:
            return p>q
        return p*d>=int(strict)
    return (all(vertex(x,strict) for x in (u,v)) and
            all(ok(*z) for z in positive_signs([P,Q,D])))


def run():
    a=(1,1,4,3)
    b=(9,1,1,0)
    assert reversal([a,b])==(0,1)
    assert not vertex((10,2,5,3))
    tangent=[(1,1,5,4),(9,1,13,4)]
    assert reversal(tangent) is None and reversal(tangent,True)==(0,1)
    assert reversal(tangent[::-1],True)==(0,1)
    assert alignment([(1,9,3),(9,1,3)])==dict(defined=True,passes=False,witness=[0,1])
    assert alignment([(1,4,2),(4,1,2)])["passes"]
    assert not alignment([(0,1,0)])["defined"]
    assert list(zip(*(schedules(z,True) for z in zip(*[a,b]))))==[(12,4,13,9),(28,4,7,3)]
    print("strict reversal, interior tie, direction boundary and metric vertices passed")
    r=Random(5484)
    n=0
    for u,v in combinations(list(product((1,2),(1,3),(-1,0,1),(-1,0,1))),2):
        for strict in (True,False):
            if vertex(u,strict) and vertex(v,strict):
                assert edge(u,v,strict)==reference(u,v,strict)
                n+=1
    changes=0
    for i in range(300):
        u,v=[(r.randint(1,40),r.randint(1,40),r.randint(-20,20),r.randint(-20,20)) for _ in range(2)]
        strict=bool(i%2)
        got=reversal([u,v],strict)
        assert (got is None)==reference(u,v,strict)
        changes+=got==(0,1)
        n+=1
    print(n,"Sturm comparisons with strict and weak priority,",changes,"interior failures in random part")
    checks=0
    for _ in range(60):
        rows=[(r.randint(1,18),r.randint(1,18),r.randint(-8,8),r.randint(-8,8)) for _ in range(4)]
        for strict in (False,True):
            assert (reversal(rows,strict) is None)==all(reference(u,v,strict)
                                                        for u,v in combinations(rows,2))
    for masks in product(range(8),repeat=3):
        overlap=max([0]+[k for k in range(1,4) for ids in combinations(range(3),k)
                         if sum(all((masks[i]>>j)&1 for i in ids) for j in range(3))>=k])
        assert obstruction(masks)==overlap
        checks+=1
    print("120 four-vertex tests and",checks,"crossing graphs verified")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run()
