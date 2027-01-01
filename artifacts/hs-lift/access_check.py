"""Finite checks for counts, rounding, joint and local. No asymptotic claims."""
from collections import defaultdict
from fractions import Fraction
from functools import cache, reduce
from itertools import combinations, product
from math import exp, log, prod
from operator import or_


def joint():
    def sign(v):
        return (v > 0)-(v < 0)

    # Scale both affine scores by 64 to retain exact ties.
    groups = defaultdict(list)
    for a, b, c, d in product((0, 1), repeat=4):
        groups[a+c, b+c, d].append((64*(a+4*b+5*c+9*d-5),
                                    64*(2*a-b+c+4*d)+c-32))
    assert len(groups) == 14
    for scores in groups.values():
        assert len({(sign(s), sign(t)) for s, t in scores}) == 1
    # At 1100 and 0010 the column error fits (0, 1/16). Raising
    # the second threshold to one makes that same substitution fail.
    pair = sorted(groups[1, 1, 0])
    assert pair == [(0, 32), (0, 33)]
    assert [t-32 for s, t in pair] == [0, 1]
    print("words, signatures, scaled scores at the collision",
          sum(map(len, groups.values())), len(groups), pair)


def fourier():
    # Center two signed sums on x = 1100. The numerators below use
    # denominator 4 per bit. Each sum lies in [-1,2], so mod 4 suffices.
    rows = ((1, 0, 1, -1), (0, 1, 1, -1))
    x = (1, 1, 0, 0)
    q = (3, 3, 2, 1)
    for row in rows:
        assert sum(a*(b-4*t) for a, b, t in zip(row, q, x)) == 0
    mass = sum(prod(b if bit else 4-b for b, bit in zip(q, z))
               for z in product((0, 1), repeat=4)
               if z[0]+z[2]-z[3] == z[1]+z[2]-z[3] == 1)
    total = 0
    for h, k in product(range(4), repeat=2):
        v = [(h*a+k*b+2) % 4 - 2 for a, b in zip(*rows)]
        psi = prod((4-b+b*1j**(u % 4))*1j**((-u*t) % 4)
                   for u, b, t in zip(v, q, x))
        variance = sum(b*(4-b)*u*u for u, b in zip(v, q))/4**4
        assert abs(psi)/4**4 <= exp(-8*variance) + 1e-14
        total += psi
    assert total == 16*mass and mass == 78
    print("direct and Fourier match probability", Fraction(mass, 4**4))


def nonempty(items):
    for size in range(1, len(items)+1):
        yield from combinations(items, size)


def local():
    # Nonempty bit masks encode sets. Check (1) on each coefficient
    # basis vector, then (2) on every background and coin assignment.
    families = reservations = cases = 0
    for family in nonempty(range(1, 16)):
        if any(f & e == f and f not in family for e in family for f in range(1, e)):
            continue
        families += 1
        above = {e: [f for f in family if e & f == e] for e in family}
        g = []
        for x in range(16):
            values = {e: sum((-1)**(f ^ e).bit_count() for f in above[e]
                             if f & x == f) for e in family}
            for f in family:
                assert sum(values[e] for e in above[f]) == (f & x == f)
            g.append(values)
        hood = {e: reduce(or_, (f for f in family if e & f)) for e in family}
        for chosen in nonempty(family):
            if any(hood[e] & hood[f] for e, f in combinations(chosen, 2)):
                continue
            reservations += 1
            clear = sum(hood[e] for e in chosen)
            for coins in product((0, 1), repeat=len(chosen)):
                on = {e for e, b in zip(chosen, coins) if b}
                for x in range(16):
                    base = x & ~clear
                    word = base | sum(on)
                    assert all(g[word][e] == g[base][e] + (e in on) for e in family)
                    cases += 1
    assert (families, reservations, cases) == (166, 1457, 57440)
    print("families, nonempty reservations, coin/background cases",
          families, reservations, cases)


def deletion():
    # One row, the indicator of t^51 sites. Test the first selection
    # without allocating the ambient vector. Take B = M = 1.
    t = 10**6
    n, k, sites = t**64, t**7, t**51
    p = Fraction(1, 16*t**16)
    limit = 100*k/p
    eta = Fraction(1, 10**8*k)
    theta = eta/(2*k)
    old, new = eta/(4*k), Fraction(1, 4*k)
    assert 100*log(100*n) <= k
    assert Fraction(1, n**8) < sites*theta**2 <= limit
    assert old < theta < new and sites > t**48
    assert k*limit/old**2 == 16*10**18*k**6/p
    assert k*limit/new**2 == 1600*k**4/p < t**48
    # Even the unregularized projection diagonal passes the second test.
    assert Fraction(1, sites) <= p**2/(10**6*k)
    print("old deletions / error budget, new deletions", sites//t**48, 0)


def interleaving():
    # Identify a one-hot table by scalar reads. A free word is one-hot
    # at any other index. Two reads always admit 00 on every table.
    @cache
    def depth(states, free):
        if len({t for t, w in states}) == 1:
            return 0
        costs = []
        for source, cost, left in ((0, 1, free), (1, 0, free-1)):
            if left < 0:
                continue
            for i in range(4):
                yes = frozenset(s for s in states if s[source] == i)
                if yes and yes != states:
                    costs.append(cost + max(depth(yes, left), depth(states-yes, left)))
        return min(costs)

    states = frozenset((t, w) for t, w in product(range(4), repeat=2) if t != w)
    costs = [depth(states, q) for q in range(4)]
    assert costs == [3, 3, 3, 2]
    print("minimax scalar costs with 0 through 3 free reads", costs)


if __name__ == "__main__":
    joint()
    fourier()
    local()
    deletion()
    interleaving()
