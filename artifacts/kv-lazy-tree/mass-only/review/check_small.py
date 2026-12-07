"""Exact adaptive two-region calculation and a mass/maximum separation."""
from fractions import Fraction as F
from itertools import product


def intervals(cuts):
    points = sorted(set([F(0), F(1), *cuts]))
    return [((left+right)/2, right-left) for left, right in zip(points, points[1:])]


def adaptive():
    # One recent unit window. R contains equal weights c and rates 1,2.
    # A disjoint singleton has weight 1/2. Its first-level hit determines
    # whether the shadow of R proceeds, while the actual rule uses all hits.
    x = 1-F(7,8)**3
    c = x/3
    threshold2 = x
    p2 = c/threshold2
    e1, e2 = 1-F(7,8), 1-F(7,8)**2
    assert e1 >= c and e2 >= c and x == 1-(1-e1)*(1-e2)
    total = hit_mass = open_mass = F(0)
    for (u, a), (v, b), (y, d) in product(intervals([e1, c, p2]),
            intervals([e2, c, p2]), intervals([F(1,2)])):
        outside = y <= F(1,2)
        second = (u <= c or outside) and v > c
        shadow_second = outside
        hit1 = min(u, v) <= c
        hit2 = min(u, v) <= p2
        opened = (u <= e1 or v <= e2) or second
        shadow_opened = (u <= e1 or v <= e2) or shadow_second
        hit = hit1 or (second and hit2)
        shadow_hit = hit1 or (shadow_second and hit2)
        assert hit == shadow_hit and opened == shadow_opened
        assert not hit or opened
        mass = a*b*d
        total += mass
        hit_mass += int(hit)*mass
        open_mass += int(opened)*mass
    assert total == 1
    assert hit_mass == 1-((1-c)**2+(1-p2)**2)/2
    assert open_mass == (1+x)/2
    assert open_mass < 3*hit_mass
    print('Adaptive true hit', hit_mass, 'sum-only trigger', open_mass)


def strict_separation():
    for depth in range(12):
        n = 2**depth
        rates = [F(2,3)**(i-1).bit_length() for i in range(1,n+1)]
        for j in range(depth+1):
            m = 2**j
            for first in range(0,n,m):
                sub = rates[first:first+m]
                mass_ratio = sum(sub)/(m*min(sub))
                peak_ratio = max(sub)/min(sub)
                if first == 0:
                    assert mass_ratio == 2-F(3,4)**j and peak_ratio == F(3,2)**j
                else:
                    assert mass_ratio == peak_ratio == 1
    print('All dyadic regions through 2^11 verified for the strict separation.')


if __name__ == '__main__':
    adaptive()
    strict_separation()
