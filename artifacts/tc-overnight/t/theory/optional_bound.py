"""Exact simultaneous risk calculation for variable-length Kendall pilots."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb

if __package__:
    from .pilot_kendall import hinge_table
else:
    from pilot_kendall import hinge_table


def threshold(m):
    if type(m) is not int or not 32<=m<=64:
        raise ValueError("wrong inspection size")
    c = comb(m,2)
    return max(c*48//496, c-1512, c*183//1540 if m>=56 else 0)


def finite():
    """Direct counts over EVERY graph and inspection order on five vertices."""
    n,b,r,h = 5,3,2,1
    edges = list(combinations(range(n),2))
    pref = Counter()
    for p in permutations(range(n)):
        pref[tuple(sum(1<<i for i,(u,v) in enumerate(edges) if u in p[:m] and v in p[:m])
                   for m in range(b,n+1))]+=1
    count = bonus = 0
    for graph in range(1<<len(edges)):
        initial = crossings = hinge = 0
        for path,mult in pref.items():
            x = [(graph&s).bit_count() for s in path]
            hinge += mult*max(0,r-x[0])
            initial += mult*(x[0]<=h)
            crossings += mult*any(q*comb(b,2)<=h*comb(m,2) for m,q in enumerate(x,b))
        assert initial<=crossings and crossings*(r-h)<=hinge
        count += 1
        bonus += crossings>initial
    print(count,"graphs",sum(pref.values()),"permutations",bonus,"strict rescues")


def run():
    total = F()
    for b,r,h,claim in [(32,61,48,1185067062696872321),(56,195,183,13682550)]:
        high = hinge_table(64,505,b,r)[r]
        assert high==claim
        total += F(high,(r-h)*comb(64,b))
        print(b,r,h,high)
    assert total<F(1,20)
    print(total, f"{float(total):.11f}")
    print([(m,threshold(m)) for m in range(32,65,4)])
    alt = F(sum(comb(3,j)*comb(52,32-j)*max(0,61-j*(63-j)//2) for j in range(4)),
            comb(55,32))
    assert alt==F(31901,2385)>13 and 159>threshold(55)==143
    print("marked",alt)
    finite()


if __name__=="__main__":
    run()
