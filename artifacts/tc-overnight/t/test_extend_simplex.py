from collections import Counter
from random import Random

from extend_simplex import compiled, extend, split, table, grid8
from test_simplex_pilot import count


def test(p):
    h = {i:(-1,1,2,2) if i<32 else (0,0,0,0) for i in range(64)}
    f = {i:(-1,3,1,1) if i<32 else (0,0,0,0) for i in range(64)}
    assert extend(p,(h,f),4,504)["via"]=="grid"
    trap = split(p,table(h,f),504,4)
    assert trap["result"]=="violation" and trap["observed"]==1024
    s = (1<<76)-1
    h = {1:(0,0,0,0),3:(0,s,s,s)}
    f = {1:(0,0,0,0),3:(1,s,s,s)}
    assert split(p,table(h,f),0,4)["weight"]==[1<<48,0,0,0]
    assert split(p,table(h,f),0,1)["result"]=="pass"
    rng = Random(160)
    counts = Counter()
    for _ in range(50):
        h,f = [{i:tuple(rng.randint(-20,20) for j in range(4)) for i in range(8)} for j in (0,1)]
        q = rng.choice([1,4])
        limit = rng.randint(11,26)
        answer = split(p,table(h,f),limit,q)
        counts[answer["result"]] += 1
        if answer["result"]=="pass":
            assert all(count(h,f,w)<=limit for w in grid8(q))
        if answer["result"]=="violation":
            assert count(h,f,answer["weight"])>limit
    print("grid witness verified, isolated tie at large coefficients tested")
    print("tiny tests",sorted(counts.items()))


if __name__=="__main__":
    with compiled() as p:
        test(p)
