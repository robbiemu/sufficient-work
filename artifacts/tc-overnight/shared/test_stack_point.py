"""Check the price leaves on small nonconvex multiclass instances."""
from fractions import Fraction as F
from itertools import product
from random import Random

import stack_point as sp


def test():
    rng = Random(47234)
    tested = prices = stops = 0
    for _ in range(500):
        groups = []
        for j in range(rng.randrange(1,7)):
            count = rng.randint(1,5)
            groups.append(list(zip(sorted(rng.sample(range(30),count)),
                                   sorted(rng.sample(range(30),count),reverse=True))))
        points = [(sum(z[0] for z in q),sum(z[1] for z in q)) for q in product(*groups)]
        bottom,top = min(points)[0],max(points)[0]
        assert sp.solve(groups,bottom-1)["status"]=="infeasible"
        for target in (F(bottom),F(top),F(bottom+top,2)):
            z = sp.solve(groups,target)
            check = sp.verify(groups,target,z)
            best = min(a for b,a in points if b<=target)
            assert z["first"]==best
            assert all(a>=best for b,a in points if not check["strict_upper"] or b<F(check["strict_upper"]))
            tested += 1
            prices += check["prices"]
            stops += sp.solve(groups,target,max_nodes=1)["status"]=="unknown"
    print("targets",tested,"prices",prices,"forced incomplete",stops)
    groups = [[(0,2),(2,1)],[(1,3),(4,0)]]
    q = sp.solve(groups,F(7,2))
    q["proof"].pop()
    try:
        sp.verify(groups,F(7,2),q)
    except AssertionError:
        print("incomplete partition rejected")
    else:
        raise AssertionError("bad proof passed")


if __name__=="__main__":
    test()
