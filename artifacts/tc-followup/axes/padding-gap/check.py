"""Exact controls for the incidence source, projection and concentration."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm, prod


def covariance():
    for a,b in product((Q(j,48) for j in range(49)), repeat=2):
        v = a*b*(1-a*b)
        p = a*b
        d = min(p,1-p)
        t = b*b*a*(1-a)+a*a*b*(1-b)
        assert t == p*(a+b-2*p) == v-a*(1-a)*b*(1-b)
        assert 4*t*t >= d**3 and v == d*(1-d)
    for s in (2,4,8,16,32):
        k = s*s
        a = Q(1,s)
        assert k*a*a == 1
        assert 2*k*a**3*(1-a) == 2*a-2*a*a
    print("projection checks",49**2, "balanced cancellations",5)


def grid():
    edges = list(combinations(range(1,6),2))
    d = {e:Q(8,i+1) for i,e in enumerate(edges)}
    b = Q(1,128)
    assert lcm(*(x.denominator for x in d.values())) == 315
    assert (315*b).denominator == 128
    p = Q(10,4)+20*b*(1-b)
    assert p == Q(10875,4096)
    assert sum(Q(j,16)*(1-Q(j,16)) for j in range(1,11)) == Q(495,256)
    # A fractional first private coordinate forces all other coordinates
    # integral. For each triangle enumerate residues mod 1 for that coordinate.
    digits = (-1,0,1)
    choices = tuple(product(digits,repeat=3))
    for edge in edges:
        a,c = edge
        possible = set(range(315))
        for i in sorted(set(range(1,6))-{a,c}):
            tri = (edge,tuple(sorted((a,i))),tuple(sorted((c,i))))
            # Edge signs are absorbed in the independently enumerated digits.
            nums = [int(315*d[e]) for e in tri]
            assert all(t == 315*d[e] for t,e in zip(nums,tri))
            possible &= {sum(x*y for x,y in zip(nums,z))%315 for z in choices}
        assert 0 in possible and 315*b not in possible
        if edge == (1,2):
            assert possible == {0}
        print("edge", ''.join(map(str,edge)), "possible residues", *sorted(possible))
    # Every nonzero integral centered bottom weight has at least two unit
    # entries. Only a single edge can meet the whole support.
    good = 0
    for x in product(digits,repeat=5):
        if sum(x) == 0 and any(x):
            supp = {i for i,z in enumerate(x,1) if z}
            assert len(supp)>=2 and sum(supp<=set(e) for e in edges)<=1
            good += 1
    print("nonzero centered ternary weights",good, "first price",p)


def spread():
    # Signed channels, including half-integers and both deterministic signs.
    total = tight = 0
    for terms in product(range(-8,9),repeat=4):
        t = sum(terms)
        if abs(t)>8:
            continue
        d = [min(abs(z),8-abs(z)) for z in terms]
        v = sum(z*(8-z) for z in d)
        best = abs(t)*(8-abs(t))
        assert v >= best
        assert (v==best) == (sum(z!=0 for z in d)<=1)
        total += 1
        tight += v==best
    print("four-term decompositions and exact minima",total,tight)


if __name__ == "__main__":
    assert __debug__
    covariance()
    grid()
    spread()
