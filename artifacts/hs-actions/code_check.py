"""Run python3 -B artifacts/hs-actions/code_check.py (Python 3.12+).

Exact d=4 checks of the comparison gates, noisy search and digit decoder.
Use every linear functional and exhaustive nearest words. No fast decoder,
half-submatrix construction, gap estimate or asymptotic work check.
"""

from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import isqrt
from operator import xor


d, R = 4, 16
X, Y, F = range(d), range(d, 4*d), range(4*d)
B = 2*d*d
H = (2*B).bit_length()-1
root = (-B, B, 0)


def mul(a, b):
    # GF(16) modulo z^4 + z + 1.
    c = 0
    while b:
        if b & 1:
            c ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= 0b10011
    return c


inv = {a: next(b for b in F if mul(a, b) == 1) for a in F if a}


def bit(f, a):
    return (f & a).bit_count() % 2


def encode(u):
    return [[sum(bit(f, inv[x ^ y])*u[x] for x in X) for f in F] for y in Y]


def raw(v):
    return [sum((1-2*bit(i, j))*a for j, a in enumerate(v)) for i in range(len(v))]


def walsh(v):
    return [Fraction(a, isqrt(len(v))) for a in raw(v)]


def gate(a, v):
    """Signed dyadic multiplier, retaining only the last slot."""
    n = abs(a)*(1 << R)
    assert n.denominator == 1 and n < 1 << R
    out = Fraction(0)
    for j in range(R):
        b = (int(n) >> j) & 1
        out = (out + b*(-v if a < 0 else v))/2
    assert out == a*v
    return out


def spectral(u):
    v = walsh([Fraction(a, d) for a in u])
    g = [[None]*len(F) for _ in Y]
    for coset in (d, 2*d, 3*d):
        for f in F:
            c = [bit(f, inv[coset ^ i]) for i in X]
            z = [gate(Fraction(a, 2*d), b) for a, b in zip(raw(c), v)]
            for i, value in enumerate(walsh(z)):
                g[(coset ^ i)-d][f] = int(2*d*d*value)
                assert value == Fraction(g[(coset ^ i)-d][f], 2*d*d)
    assert g == encode(u)
    return g


def comparisons():
    # For each cutoff k test g > k-1/2. Spread a terminal-slot impulse.
    carrier = walsh([0]*(R-1)+[1])
    table = {}
    for k in range(-B, B+1):
        threshold = gate(Fraction(2*k-1, 8*d*d), 1)
        for g in range(-B, B):
            delta = Fraction(g, 4*d*d)-threshold
            signs = {(c*delta > 0) ^ bool(bit(i, R-1)) for i, c in enumerate(carrier)}
            assert signs == {g >= k}
            assert abs(delta) >= Fraction(1, 8*d*d)
            table[g, k] = signs.pop()
    return table


def cutoffs(node):
    lo, hi, _ = node
    return lo, hi, (lo+hi)//2


def move(node, reply):
    lo, hi, tail = node
    lower, upper, right = reply
    if not lower or upper:
        if tail:
            return lo, hi, tail-1
        width = min(2*B, 2*(hi-lo))
        parent = lo-(lo+B) % width
        return parent, parent+width, 0
    if hi-lo == 1:
        return lo, hi, tail+1
    mid = (lo+hi)//2
    return (mid, hi, 0) if right else (lo, mid, 0)


def all_paths(table):
    # Retain the cheapest history at each node. A changed triple costs one.
    triples = list(product((False, True), repeat=3))
    for g in range(-B, B):
        costs = {root: 0}
        for _ in range(4*H):
            nxt = {}
            for node, cost in costs.items():
                truth = tuple(table[g, k] for k in cutoffs(node))
                for reply in triples:
                    c = cost+(reply != truth)
                    if c <= H:
                        j = move(node, reply)
                        nxt[j] = min(c, nxt.get(j, H+1))
            costs = nxt
        assert {(a, b) for a, b, _ in costs} == {(g, g+1)}


def search(g, table, y, f):
    # Force a persistent -1 error in four whole inner codeword patterns
    # and three positions of each other word. Give remaining paths H lies.
    bad = bit(f, y) if y < 2*d else (f+y) % len(F) < 3
    node = root
    for t in range(4*H):
        reply = [table[g-bad, k] for k in cutoffs(node)]
        if not bad and (t+f) % 4 == 0:
            reply[t % 3] ^= True
        node = move(node, reply)
    assert node[:2] == (g-bad, g-bad+1)
    return node[0]


def distance(a, b):
    return sum(x != y for x, y in zip(a, b, strict=True))


inner = {a: tuple(bit(f, a) for f in F) for a in F}
outer = {b: tuple(reduce(xor, (inv[x ^ y] for x in X if b[x]), 0) for y in Y)
         for b in product((0, 1), repeat=d)}


def nearest(word, book):
    return min((distance(word, code), key) for key, code in book.items())


def decode(rows):
    u, m = [0]*d, 1
    while m <= 2*d:
        symbols = [nearest([v % 2 for v in row], inner)[1] for row in rows]
        errors, digit = nearest(symbols, outer)
        assert errors == 4
        u = [a+m*b for a, b in zip(u, digit)]
        rows = [[(v-c)//2 for v, c in zip(row, correction)]
                for row, correction in zip(rows, encode(digit))]
        m *= 2
    return tuple(a if a <= d else a-m for a in u)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    table = comparisons()
    all_paths(table)
    print('search', 2*B, 'targets,', 4*H, 'steps, up to', H, 'bad triples')
    distances = [min(distance(a, b) for a, b in combinations(book.values(), 2))
                 for book in (inner, outer)]
    assert distances == [8, 11]
    # At four altered bits the inner decoder can tie between 0 and 1.
    halfway = inner[0][:8]+inner[1][8:]
    assert distance(halfway, inner[0]) == distance(halfway, inner[1]) == 4
    print('inner and outer minimum distances', distances)
    signs = list(product((-1, 1), repeat=d))
    cases = {tuple(a*b for a, b in zip(s, raw(t))) for s, t in product(signs, repeat=2)}
    assert len(cases) == 24
    cases.add((-4, -1, 3, 4))  # Also exercise odd inputs and both signed endpoints.
    for u in sorted(cases):
        g = spectral(u)
        received = [[search(row[f], table, y, f) for f in F] for y, row in zip(Y, g)]
        assert decode(received) == u
    print('recovered', len(cases), 'vectors with four wrong symbols per digit')
