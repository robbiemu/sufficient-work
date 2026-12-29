"""All endpoint equality patterns for one unordered projective five-set.

Coefficient tuples are in increasing order. The empty tuple is zero.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd, lcm

from klein import P, PERMS, compose, require


def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def subtract(a, b):
    return trim((a[i] if i < len(a) else 0)-(b[i] if i < len(b) else 0)
                for i in range(max(len(a), len(b))))


def multiply(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return trim(c)


def divide(a, b):
    require(b)
    q = ()
    while len(a) >= len(b):
        term = (0,)*(len(a)-len(b))+(Fraction(a[-1], b[-1]),)
        a = subtract(a, multiply(term, b))
        q = subtract(q, tuple(-t for t in term))
    return q, a


def primitive(a):
    if not a:
        return a
    d = lcm(*(Fraction(x).denominator for x in a))
    b = tuple(int(x*d) for x in a)
    content = gcd(*b)*(1 if b[-1] > 0 else -1)
    return tuple(x//content for x in b)


def bezout(a, b):
    """Primitive gcd and a denominator clearing its two Bezout coefficients."""
    u, v, w, z = (1,), (), (), (1,)
    while b:
        q, r = divide(a, b)
        a, b = b, r
        u, v = v, subtract(u, multiply(q, v))
        w, z = z, subtract(w, multiply(q, z))
    g = primitive(a)
    scale = Fraction(g[-1], a[-1])
    return g, lcm(*(Fraction(x*scale).denominator for x in u+w))


def comparison_factors(comparisons):
    # Split into relatively prime factors. Irreducibility is unnecessary.
    factors = {primitive(a) for a in comparisons if len(a) > 1}
    while True:
        for a, b in combinations(sorted(factors), 2):
            g, _ = bezout(a, b)
            if len(g) > 1:
                factors.remove(a)
                factors.remove(b)
                factors.update((g, primitive(divide(a,g)[0]), primitive(divide(b,g)[0])))
                factors.discard((1,))
                break
        else:
            break
    for h in comparisons:
        if not h:
            continue
        require(gcd(*h) in (1,2))
        r = primitive(h)
        for f in factors:
            while True:
                q, rem = divide(r, f)
                if rem:
                    break
                require(all(x == int(x) for x in q))
                r = q
        require(r == (1,))
    for a, b in combinations(sorted(factors), 2):
        g, d = bezout(a,b)
        require(g == (1,) and d in (1,2,3,4,5,7,8,11,13,19))
    return factors


def det(a, b):
    return subtract(multiply(a[0],b[1]), multiply(a[1],b[0]))


def ratio(x, y, z, u):
    return multiply(det(u,y),det(z,x)), multiply(det(u,x),det(z,y))


def repeated(turn):
    infinity, zero, one = ((1,),()), ((),(1,)), ((1,),(1,))
    x = ((0,1),(1,))
    y = ((1,-1),(1,)) if turn == 2 else ((1,),(1,-1))
    marks = infinity, zero, one, x, y
    forms = {p: tuple(ratio(*(marks[p.index(i)] for i in (0,1,2,j)))
                      for j in (3,4)) for p in PERMS}
    values = sorted({v for pair in forms.values() for v in pair})
    comparisons = {det(v,w) for v,w in combinations(values,2)}
    factors = comparison_factors(comparisons)
    require(len(factors) == (19 if turn == 2 else 27))

    def pattern(vanishes):
        if any(vanishes(det(a,b)) for a,b in combinations(marks,2)):
            return
        reps = []
        ids = {}
        for v in values:
            for j,w in enumerate(reps):
                if vanishes(det(v,w)):
                    ids[v] = j
                    break
            else:
                ids[v] = len(reps)
                reps.append(v)
        yield {p: tuple(ids[x] for x in pair) for p,pair in forms.items()}

    yield from pattern(lambda h: not h)
    for f in sorted(factors):
        yield from pattern(lambda h: not divide(h,f)[1])
    for prime in (7,11,19):
        for t in range(2,prime):
            yield from pattern(lambda h: sum(x*t**i for i,x in enumerate(h)) % prime == 0)


def distinct(harmonic, equianharmonic):
    # Each deletion has a disjoint symbol set. Model the anharmonic action
    # on a generic, harmonic or equianharmonic parameter inside F_67.
    values = [3]*5
    if harmonic:
        values[4] = -1
    if equianharmonic:
        values[3] = 30

    def coord(p, j):
        omitted = p.index(7-j)
        t = values[omitted]
        marks = iter((((1,),()),((),(1,)),((1,),(1,)),((t,),(1,))))
        local = {i: next(marks) for i in P if i != omitted}
        a,b = ratio(*(local[p.index(i)] for i in (0,1,2,j)))
        return omitted, a[0]*pow(b[0],-1,67) % 67

    return {p: (coord(p,3),coord(p,4)) for p in PERMS}


def fingerprint(edges):
    def renamed(g):
        lookup = {}
        return tuple(lookup.setdefault(x,len(lookup))
                     for p in PERMS for x in edges[compose(p,g)])
    return min(renamed(g) for g in PERMS)


def partitions():
    tables = [distinct(h,e) for h in (False,True) for e in (False,True)]
    tables.extend(repeated(2))
    tables.extend(repeated(3))
    seen = set()
    for edges in tables:
        code = fingerprint(edges)
        if code in seen:
            continue
        seen.add(code)
        sizes = [len({edges[p][0] for p in PERMS if p[i] == 4}) for i in P]
        require(all(x in (2,3,6) for x in sizes))
        eq = {edges[p][0] for p in PERMS if sizes[p.index(4)] == 2}
        yield edges, eq
