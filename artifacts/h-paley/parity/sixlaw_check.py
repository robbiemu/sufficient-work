"""Transitive six-row parity. Run with five.py on the import path."""

from functools import reduce
from itertools import combinations

from five import MOD, diff, identity, inertia, inv, matrix, mul, require, trace


LABELS = tuple(range(1, 7))
SUBSETS = tuple(s for r in range(3, 7) for s in combinations(LABELS, r))
PAIRS = tuple(combinations(LABELS, 2))
TRIPLES = tuple(combinations(LABELS, 3))
CORRECTION = {(i, i+1, 6) for i in range(1, 5)}
ONE = {s: identity(2*((len(s)-1)//2)) for s in SUBSETS}
G = {p: {s: inertia(s, p) for s in SUBSETS if set(p) <= set(s)} for p in PAIRS}

# For moving position z, the extra fixed-anchor class has this representative.
EXTRA = ("145", "256", "134 135 245", "245 246 356", "135 145", "246 256")


def representative(z):
    return [tuple(map(int, s)) for s in EXTRA[z-1].split()]


# A missing entry in a group element represents the identity.
def comm(x, y):
    return {s: mul(mul(x[s], y[s]), inv(mul(y[s], x[s]))) for s in x.keys() & y.keys()}


def product(x, y):
    return {s: mul(x[s], y[s]) if s in x and s in y else (x[s] if s in x else y[s])
            for s in x.keys() | y.keys()}


def delta(h, level):
    result = {s: diff(u, ONE[s]) for s, u in h.items() if u != ONE[s]}
    require(all(t % (1 << level) == 0 for u in result.values() for row in u for t in row),
            ("wrong valuation", level))
    return result


# A missing entry in an increment represents zero.
def times(a, b):
    return {s: mul(a[s], b[s]) for s in a.keys() & b.keys()}


def pairing(a, b):
    return sum(trace(a[s], b[s]) for s in a.keys() & b.keys()) % MOD


def zero(a, b):
    require(pairing(a, b) == 0, "nonzero trace sum")


def groups():
    a2 = [delta(product(x, x), 2) for x in G.values()]
    a3, c3, canonical = [], [], {}
    for p, q in combinations(PAIRS, 2):
        x = comm(G[p], G[q])
        t = tuple(sorted(set(p+q)))
        if len(t) == 4:
            a3.append(delta(x, 3))
        elif t in canonical:
            a3.append(delta(product(x, {s: inv(u) for s, u in canonical[t].items()}), 3))
        else:
            # For i<j<k the first pair of incident edges is ij, ik.
            canonical[t] = x
            a3.append(delta(product(x, x), 3))
        for h in PAIRS:
            c3.append(delta(comm(x, G[h]), 3))
    for p in PAIRS:
        if p[1]-p[0] > 1:
            a2.append(delta(reduce(product, [canonical[t] for t in TRIPLES if t[::2] == p]), 2))
    for j in LABELS[1:-1]:
        a2.append(delta(reduce(product, [canonical[t] for t in TRIPLES if t[1] == j]), 2))
    require((len(a2), len(a3), len(c3)) == (29, 105, 1575), "generator counts")
    return tuple(filter(None, a2)), tuple(filter(None, a3)), tuple(filter(None, c3))


def basis(s, index):
    # B = C + g D + (beta/8) E with q = -1+4g, in the chain basis.
    sign = (-1)**len(s)

    def entry(i, j):
        if index == 0:
            return sign*(-1 if i % 2 == 0 else 1) if i == j else 0
        if index == 1:
            return sign*4 if i == j and i % 2 == 0 else 0
        if index == 2:
            return -sign*8 if i % 2 == 0 and j % 2 == 1 and i < j else 0
        raise ValueError(index)

    return matrix(len(ONE[s]), entry)


def forms(weight, translate=None):
    def form(s, index):
        v = basis(s, index)
        if translate and s in translate:
            v = mul(translate[s], v)
        return matrix(len(v), lambda i, j: weight(s)*v[i][j])

    return tuple({s: form(s, index) for s in SUBSETS} for index in range(3))


def separable(a2, a3, c3):
    require((len(a2), len(a3), len(c3)) == (29, 75, 1029), "nontrivial generators")
    c, d, e = forms(lambda s: 1+8*int(s in CORRECTION))
    for x in a2+a3+c3:
        for f in (c, d, e):
            zero(x, f)
    for x in a2:
        cx, xc, dx = times(c, x), times(x, c), times(d, x)
        for y in a2:
            zero(y, cx)
            zero(y, dx)
            xy = times(xc, y)
            for z in a2:
                zero(z, xy)
        for y in a3+c3:
            zero(y, cx)
            zero(y, xc)
    for x in a3:
        xc = times(x, c)
        for y in a3:
            zero(y, xc)
    print("separable law", len(a2), len(a3), len(c3))


def moving_generators(z):
    spoke = {i: G[tuple(sorted((i, z)))] for i in LABELS if i != z}
    y, other = [], []
    for i, u in spoke.items():
        h = product(u, u)
        for j, v in spoke.items():
            if min(i, z) < j < max(i, z):
                h = product(h, comm(u, v))
        y.append(delta(h, 2))
    for u, v in combinations(spoke.values(), 2):
        h = comm(u, v)
        other.append(delta(product(h, h), 3))
        for f in spoke.values():
            other.append(delta(comm(h, f), 3))
    require((len(y), len(other)) == (5, 60), "moving generator counts")
    return y, other


def fixed(a2, a3, c3):
    for z in LABELS:
        translate = reduce(product, [comm(G[i, j], G[i, k]) for i, j, k in representative(z)])
        endpoint = 6 if z % 2 else 1
        rest = tuple(i for i in LABELS if i not in (z, endpoint))
        ts = {tuple(sorted((z, i, j))) for i in rest[:2] for j in rest[2:]}
        qs = {tuple(sorted((*t, endpoint))) for t in ts}
        if z % 2:
            ts = set()

        def weight(s):
            return 1+2*sum(set(s) <= set(q) for q in qs)+4*int(s in ts)

        c, d, e = forms(weight, translate)
        y, other = moving_generators(z)
        for u in y+other:
            for v in (c, d, e):
                zero(u, v)
        for u in y:
            cu, du = times(c, u), times(d, u)
            for v in a2:
                zero(v, cu)
                zero(v, du)
                cuv = times(cu, v)
                for w in a2:
                    zero(w, cuv)
            for v in a3+c3:
                zero(v, cu)
        for u in other:
            cu = times(c, u)
            for v in a2+a3:
                zero(v, cu)
    print("extra fixed-anchor laws", len(LABELS))


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            k = v.bit_length()
            if k not in pivots:
                pivots[k] = v
                break
            v ^= pivots[k]
    return len(pivots)


def mask(triples):
    return sum(1 << TRIPLES.index(t) for t in triples)


def freedom():
    c, d, e = forms(lambda s: 1)
    kernels = [(delta(product(x, x), 2), mask(t for t in TRIPLES if t[::2] == p))
               for p, x in G.items()]
    for p, q in combinations(PAIRS, 2):
        t = tuple(sorted(set(p+q)))
        kernels.append((delta(comm(G[p], G[q]), 2), mask([t]) if len(t) == 3 else 0))
    sep = [t for h, t in kernels[:len(PAIRS)]] + [
        mask(t for t in TRIPLES if t[1] == j) for j in LABELS]
    require(rank(sep) == 13, "separable dimension")
    all_rows = []
    for z in LABELS:
        residual = mask(representative(z))
        require(rank(sep+[residual]) == 14, "exceptional dimension")
        rows = []
        for quartet in combinations(LABELS, 4):
            if z not in quartet:
                continue
            a = quartet[(quartet.index(z)+2) % 4]
            b, h = (i for i in quartet if i not in (z, a))

            def spoke(i):
                return G[tuple(sorted((i, z)))]

            w = delta(comm(comm(spoke(b), spoke(h)), spoke(a)), 3)
            for f in c, d, e:
                zero(w, f)
            for s, v in w.items():
                require(trace(c[s], v) % 64 == 0, "quartet bit")
            cw = times(c, w)
            vals = {}
            for u, profile in kernels:
                val = pairing(cw, u)
                require(val % 64 == 0, "mixed increment")
                require(vals.setdefault(profile, val//64) == val//64, "consistent linear test")
            row = sum(vals[1 << i] << i for i in range(len(TRIPLES)))
            for profile, bit in vals.items():
                require(bin(row & profile).count("1") % 2 == bit, "triple test")
            for vector in sep+[residual]:
                require(bin(row & vector).count("1") % 2 == 0, "kernel")
            rows.append(row)
        require(rank(rows) == 6, "fixed rank")
        all_rows += rows
    require(rank(all_rows) == 7, "overall rank")
    print("transitive ranks 6 on each line, 7 overall")


if __name__ == "__main__":
    require(MOD == 128, "matrix modulus")
    gen = groups()
    separable(*gen)
    fixed(*gen)
    freedom()
