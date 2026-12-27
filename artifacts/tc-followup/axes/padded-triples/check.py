"""Integrate the two-channel, three-type example using integer arithmetic."""
from fractions import Fraction as F
from itertools import product, combinations
from math import lcm, prod


def law(s):
    # L=s^2, c=1/2, p=1/(2s), mu=s/2.
    assert s % 4 == 0
    p = F(1, 2*s)
    l = s*s
    mu = s//2
    v = mu*(1-p)
    offsets = [-mu//2, -1, 1, mu//2]
    prob = {}
    for a in offsets:
        other = [b for b in offsets if b != a]
        prob[a+mu] = (v*(1-2*p-sum(other))-prod(other))/prod(a-b for b in other)
    assert all(x > 0 for x in prob.values())
    for d in range(4):
        assert sum(w*prod(n-i for i in range(d)) for n,w in prob.items()) == (
            p**d*prod(l-i for i in range(d)))
    den = lcm(*(x.denominator for x in prob.values()))
    return {n: int(x*den) for n,x in prob.items()}, den


def one(counts, l):
    # All probabilities and intersection means multiplied by l^2.
    t = prod(counts)
    pairs = []
    for i,j in combinations(range(3), 2):
        a,b = counts[i],counts[j]
        q = a*b*l
        assert (a*b*l*l-q) == a*b*l*(l-1)
        # Two of the letters have the same type, at two different positions.
        # Third type at one of them or at an unused position.
        assert (a-1)*q == a*(a-1)*b*l
        assert a*(a-1)*b*l*l-2*(a-1)*q == a*(a-1)*b*l*(l-2)
        # All three types different. The pair shares one position.
        assert q*counts[3-i-j]-t == t*(l-1)
        pairs.append(q-t)
    # Three distinct positions and types.
    assert t*l*l-sum((z+t)*counts[2-i] for i,z in enumerate(pairs))+2*t == (
        t*(l-1)*(l-2))
    assert sum(counts) <= l and min(pairs) >= 0
    return t, pairs


def square(a, d):
    # d times second moment of integer adjacent rounding of a/d.
    j,r = divmod(a, d)
    return (d-r)*j*j+r*(j+1)**2


def run(s):
    l = s*s
    law0, den = law(s)
    groups = [(z, prod(law0[i] for i in z), *one(z, l)) for z in product(law0, repeat=3)]
    mass = x = y = x2 = y2 = special = 0
    for (a,pa,t,u),(b,pb,v,w) in product(groups, repeat=2):
        d = l*l-t-v
        assert d > 0
        for counts,pairs in ((a,u),(b,w)):
            need = [(z+d-1)//d for z in pairs]
            for i,h in enumerate(reversed(need)):
                assert sum(need)-h <= counts[i]
        # All pairs can be assigned to disjoint positions. The two special
        # events contribute (+1,+1) and (-1,+1) respectively.
        z1, z2 = u[0]-w[0], u[1]+w[1]
        p = pa*pb
        mass += p*l*l
        x += p*(z1+t-v)
        y += p*(z2+t+v)
        x2 += p*(square(z1, d)+t+v)
        y2 += p*(square(z2, d)+t+v)
        special += p*(t+v)
    assert mass == den**6*l*l and x == 0 and 2*y == mass
    gap1, gap2 = F(x2,mass), F(y2,mass)-F(1,2)
    assert gap1 > 0 and gap2 >= 0
    # 2L independent signed products per output, with hit probability 1/(4L).
    ind = F(1,2)*(1-F(1,4*l))
    assert gap1 < ind and gap2+F(1,4) < ind
    print("copies", l, "bits", 12*l, "count states",len(groups)**2,
          "triple probability", F(special,mass))
    print("  excesses", gap1, gap2, "independent losses", ind, ind)
    print("  sqrt(width) times sum", f"{(2*l)**.5*float(gap1+gap2):.9f}")


if __name__ == "__main__":
    assert __debug__
    for s in (32, 64, 128, 256, 512, 1024):
        run(s)
