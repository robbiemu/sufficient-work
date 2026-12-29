"""Finite steps for the five-row theorem. All matrices use integer residues."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import isqrt, prod

LABELS = (1, 2, 3, 4, 5)
PAIRS = tuple(combinations(LABELS, 2))
TRIPLES = tuple(combinations(LABELS, 3))
QUADS = tuple(combinations(LABELS, 4))
SUBSETS = (*TRIPLES, *QUADS, LABELS)
MOD = 128  # Also used to check the change at bit six.


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def mul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(r, c)) % MOD
                       for c in zip(*b)) for r in a)


def diff(a, b):
    return tuple(tuple((x-y) % MOD for x, y in zip(r, s)) for r, s in zip(a, b))


def trace(a, b):
    return sum(x*y for r, c in zip(a, zip(*b)) for x, y in zip(r, c)) % MOD


def matrix(n, fn):
    return tuple(tuple(fn(i, j) % MOD for j in range(n)) for i in range(n))


@cache
def identity(n):
    return matrix(n, lambda i, j: int(i == j))


@cache
def inertia(s, p):
    n = 2*((len(s)-1)//2)
    a, b = p
    if a not in s or b not in s:
        return identity(n)
    l, r = s.index(a), s.index(b)
    v = tuple(int(l <= i < r) - int(r == n+1 and i % 2 == 0) for i in range(n))
    # v^T J with J the alternating chain pairing, J[i,i+1] = 1.
    w = tuple((v[j-1] if j else 0) - (v[j+1] if j < n-1 else 0) for j in range(n))
    return matrix(n, lambda i, j: (i == j) + 2*v[i]*w[j])


def cusp(q, s, extra=0):
    # The same upper entry is used on both handles and all normalized cubics.
    beta = 8*((q+1)//4 % 2) + extra
    if len(s) == 3:
        return ((-q, beta), (0, -1))
    if len(s) == 4:
        return ((q, -beta), (0, 1))
    change = ((1, 0, 1, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
    undo = ((1, 0, -1, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
    blocks = ((-q, beta, 0, 0), (0, -1, 0, 0), (0, 0, -q, beta), (0, 0, 0, -1))
    return mul(mul(change, blocks), undo)

def joint(a, b):
    return tuple(map(mul, a, b))


@cache
def inv(x):
    # Inverse of I+D via 1-D+D^2-...+D^6, with D even.
    one = identity(len(x))
    v = diff(x, one)
    y = one
    for _ in range(6):
        y = diff(one, mul(v, y))
    require(mul(y, x) == one, "inverse")
    return y


def comm(a, b):
    return joint(joint(a, b), tuple(map(inv, joint(b, a))))


def reduce(a, q):
    return tuple(tuple(tuple(v % q for v in row) for row in x) for x in a)


ONE = tuple(identity(2*((len(s)-1)//2)) for s in SUBSETS)
LOOPS = {p: tuple(inertia(s, p) for s in SUBSETS) for p in PAIRS}


def generators():
    g = list(LOOPS.values())
    first = {joint(x, x) for x in g} | {comm(x, y) for x, y in combinations(g, 2)}
    second = {comm(x, y) for x in g for y in first}
    third = {comm(x, y) for x in g for y in second}
    all_words = {reduce(x, 64) for x in first | second | third}
    return all_words, list({reduce(x, 16): x for x in all_words}.values())


def action(q, mask, extra=0):
    f = tuple(cusp(q, s, extra) for s in SUBSETS)
    for i, p in enumerate(PAIRS):
        if mask >> i & 1:
            f = joint(LOOPS[p], f)
    return f


def negative(mask, i, j):
    p = (min(i, j), max(i, j))
    return (i > j) ^ (mask >> PAIRS.index(p) & 1)


@cache
def correction(mask):
    def diagonal(s):
        return sum(prod((-1)**negative(mask, i, j) for i in s if i != j) for j in s)
    return [len(s) % 2 - diagonal(s) for s in SUBSETS]

# Reverse 15 and 24 from the ascending order to get the second type.
SPECIAL = sum(1 << PAIRS.index(p) for p in [(1, 5), (2, 4)])


def formula(q, mask, t):
    abc, abd, abe, acd, ace, ade, bcd, bce, bde, cde = t
    if mask == 0:
        u, v = abd+abe+acd+ace, ace+ade+bce+bde
        return (u*v + abe+bce+cde) % 2
    require(mask == SPECIAL, "tournament")
    a, b, c = abc+ace+cde, acd+ade+bde, abd+abe+bce
    return ((q+1)//4 + a*b+b*c+c*a) % 2


def verify(q, mask, word, f):
    w = [d-trace(a, b) for a, b, d in zip(word, f, correction(mask))]
    u = q+1+sum(w)
    require(u % 32 == 0 and all((q+1+x) % 8 == 0 for x in w[:10]), "divisions")
    t = [(q+1+x)//8 for x in w[:10]]
    require((u//32) % 2 == formula(q, mask, t), (q, mask, w, t))


def laws():
    words, reps = generators()
    products = [joint(a, b) for a in reps for b in reps]
    require(len(words) == 686 and len(products) == 3136, "word counts")
    for mask in [0, SPECIAL]:
        for q in range(3, 64, 4):
            for extra in (0, 16):
                verify(q, mask, ONE, action(q, mask, extra))
            if q < 16:
                f = action(q, mask)
                for x in words:
                    verify(q, mask, x, f)
                for x in products:
                    verify(q, mask, x, f)
    print("two laws", len(words), len(reps), len(products))

def critical(mask, s):
    wins = sorted(sum(1-negative(mask, i, j) for j in s if i != j) for i in s)
    return wins in ([1, 1, 1], [0, 2, 2, 2], [1, 1, 1, 3])


def transitive_span(mask, quads):
    tests = [s for s in quads if critical(mask, s)]
    span = {0}
    for t in TRIPLES:
        if 5 not in t or critical(mask, t):
            continue
        vec = sum(1 << j for j, s in enumerate(tests) if set(t) < set(s))
        span |= {x ^ vec for x in span}
    require(len(span) == 2**len(tests), "moving rank")
    return len(tests)


def change(word, f):
    return trace(diff(word, identity(len(word))), f)


def changes(words, fq, index):
    span = {(0, 0)}
    for x in words:
        r = change(x[index], fq[index]) % 64
        s = change(x[-1], fq[-1]) % 64
        require(r % 32 == s % 32 == 0, "bit five")
        span |= {(a ^ r, b ^ s) for a, b in span}
    return (0, 32) in span


def labelings():
    result = {}
    for mask in (0, SPECIAL):
        for p in permutations(LABELS):
            z = sum(negative(mask, p[i-1], p[j-1]) << k
                    for k, (i, j) in enumerate(PAIRS))
            require(result.setdefault(z, mask) == mask, "overlap")
    require(Counter(result.values()) == {0: 120, SPECIAL: 40}, "symmetries")
    return result

def free():
    fam = labelings()
    short = {s: [] for s in QUADS if 5 in s}
    long = []
    for a, b, c, d in permutations(range(1, 5)):
        if a < b:
            x, y, z, w = [LOOPS[i, 5] for i in (a, b, c, d)]
            h = comm(comm(x, y), z)
            short[tuple(sorted((a, b, c, 5)))].append(h)
            long.append(comm(h, w))
    bins = Counter()
    for mask in range(1024):
        bins[transitive_span(mask, short)] += 1
        for q in (3, 7):
            f = action(q, mask)
            can_flip = [changes(ws, f, SUBSETS.index(s)) for s, ws in short.items()]
            require(any(can_flip) == (mask not in fam), ("low bit", mask))
            higher = {change(w[-1], f[-1]) for w in long}
            require(64 in higher and higher <= {0, 64}, ("higher bits", mask))
    print("lower ranks", sorted(bins.items()), "fifth parity free", 1024-len(fam))


def columns(limit):
    totals = Counter()
    for q in range(7, limit+1, 4):
        if any(q % i == 0 for i in range(2, isqrt(q)+1)):
            continue
        bits = {x*x % q for x in range(1, q)}
        positive = [sum(1 << ((a+b) % q) for a in bits) + (1 << q) for b in range(q)]
        for mask in (0, SPECIAL):
            def visit(rows):
                j = len(rows)+1
                if j > 5:
                    a, b, c, d, e = [positive[x] for x in rows]
                    t = [(u & v & w).bit_count() for u, v, w in combinations((a, b, c, d, e), 3)]
                    expected = (a & b & c & d & e).bit_count() % 2
                    require(formula(q, mask, t) == expected, (q, rows))
                    totals[mask] += 1
                    return
                options = set(range(q)) - set(rows)
                for i, a in enumerate(rows, 1):
                    hit = {(a+b) % q for b in bits}
                    if negative(mask, i, j):
                        options -= hit
                    else:
                        options &= hit
                for x in options:
                    visit((*rows, x))
            visit((0, 1))
    print("direct panels through", limit, sorted(totals.items()))


if __name__ == "__main__":
    laws()
    free()
    columns(127)
