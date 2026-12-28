"""An isolated tie, an edge the four rays miss, and direct small counts."""
from fractions import Fraction
from itertools import combinations, product
from random import Random

from simplex_pilot import SCALE, cell_bound, halves, inspect, orders, vertices
from theory.query_sweep import maximum


def count(head,full,w):
    def difference(t,i,j):
        return sum((x-y)*z for x,y,z in zip(t[i],t[j],w))
    return sum((difference(head,i,j)<0)!=(difference(full,i,j)<0)
               for i,j in combinations(sorted(head),2))


def run():
    head = {i:(-1,1,2,2) if i<32 else (0,0,0,0) for i in range(64)}
    full = {i:(-1,3,1,1) if i<32 else (0,0,0,0) for i in range(64)}
    best,_ = maximum(head,full,(Fraction(1),))
    assert best[1][0]==0
    r = inspect(head,full,4,504)
    assert r["status"]=="violation" and count(head,full,r["weight"])==1024
    assert inspect(head,full,4,504,cap=1)["status"]=="unknown"
    print("rays",best[1][0],"tetrahedron",r["observed"],r["tree"])
    # Only the exact vertex can break the tie in favor of the smaller ID.
    h = {2:(0,-1,-1,-1),5:(0,0,0,0)}
    f = {2:(-1,-1,-1,-1),5:(0,0,0,0)}
    assert inspect(h,f,4,0)["weight"]==(SCALE,0,0,0)
    assert inspect(h,f,1,0)["upper"]==0
    rng = Random(17)
    counts = 0
    for _ in range(120):
        a,b = [{i:tuple(rng.randrange(-3,4) for _ in range(4)) for i in range(7)} for _ in range(2)]
        cell = vertices(rng.choice((0,1,4)))
        for step in range(3):
            boards = []
            for w in cell:
                pair = [orders(list(t.values()),w) for t in (a,b)]
                assert (pair[0]^pair[1]).bit_count()==count(a,b,w)
                boards.append(pair)
            upper = cell_bound(boards)
            for weights in product((0,1),repeat=4):
                if sum(weights):
                    w = tuple(sum(p*v for p,v in zip(weights,col)) for col in zip(*cell))
                    assert count(a,b,w)<=upper
                    counts += 1
            cell = rng.choice(halves(cell))
    print("verified counts under vertex bounds",counts)


if __name__=="__main__":
    run()
