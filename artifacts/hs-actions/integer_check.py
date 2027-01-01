"""Run python3 -B artifacts/hs-actions/integer_check.py (Python 3.12+).

Exact d=4 replay of (1) in code.md, with the full inner code and serial
shifted basis updates at both polynomial stages. Direct integer sums and
schoolbook polynomials only. No line construction, search or cost claim.
"""

from itertools import combinations, product, zip_longest

from code_check import F, X, Y, bit, d, distance, inv, mul, outer, raw

q, b = len(F), 4
L = q*q
J = len(Y)*L


# Polynomials over GF(16), low coefficients first, () for zero.
def trim(p):
    while p and not p[-1]:
        p = p[:-1]
    return p


def add_scaled(p, a, r):
    return trim(tuple(x ^ mul(a, y) for x, y in zip_longest(p, r, fillvalue=0)))


def evaluate(p, z):
    v = 0
    for c in reversed(p):
        v = mul(v, z) ^ c
    return v


def factors(points):
    p = (1,)
    for z in points:
        p = add_scaled((0,)+p, z, p)
    return p


def decode_poly(points, values, k):
    """Serial (U,V) basis. This replay requires every word in radius."""
    def shifted(column):
        u, v = column
        return max(len(u)-1, len(v)+k-2 if v else -1)

    cols = [((1,), ()), ((), (1,))]
    for z, w in zip(points, values, strict=True):
        residual = [evaluate(u, z) ^ mul(w, evaluate(v, z)) for u, v in cols]
        if not any(residual):
            continue
        i = min((j for j in range(2) if residual[j]), key=lambda j: shifted(cols[j]))
        a = mul(residual[1-i], inv[residual[i]])
        cols[1-i] = tuple(add_scaled(p, a, r) for p, r in zip(cols[1-i], cols[i]))
        cols[i] = tuple(add_scaled((0,)+p, z, p) for p in cols[i])

    u, v = min(cols, key=shifted)
    assert v and len(u) < len(v)+k
    quotient = [0]*k
    while u:
        assert len(u) >= len(v)
        j = len(u)-len(v)
        quotient[j] = mul(u[-1], inv[v[-1]])
        u = add_scaled(u, quotient[j], (0,)*j+v)
    p = trim(tuple(quotient))
    errors = distance(values, [evaluate(p, z) for z in points])
    assert 2*errors <= len(points)-k
    return p, errors


D = factors(X)
derivative = tuple(c if j % 2 else 0 for j, c in enumerate(D) if j)
pieces = {a: tuple(bit(f, a) for f in F) for a in F}
coeffs = {a: tuple(bit(1 << i, a) for i in range(b)) for a in F}
inner = {a: tuple(v for z in F for v in pieces[evaluate(coeffs[a], z)]) for a in F}
columns = [tuple(v for y in Y for v in inner[inv[x ^ y]]) for x in X]


def encode(u):
    return tuple(sum(a*c for a, c in zip(u, row)) for row in zip(*columns))


def decode_block(block):
    values = []
    for j in range(0, L, q):
        piece = tuple(v % 2 for v in block[j:j+q])
        values.append(min(F, key=lambda a: distance(piece, pieces[a])))
    p, errors = decode_poly(F, values, b)
    assert set(p) <= {0, 1}
    return sum(c << i for i, c in enumerate(p)), errors


def reconstruct(received):
    residues = [0]*d
    trace = []
    m = 1
    while m <= 2*d:
        blocks = [decode_block(received[j:j+L]) for j in range(0, J, L)]
        values = [mul(a, evaluate(D, y)) for y, (a, _) in zip(Y, blocks)]
        p, errors = decode_poly(Y, values, d)
        digit = tuple(mul(evaluate(p, x), inv[evaluate(derivative, x)]) for x in X)
        assert digit in outer
        changed = tuple(y for y, (a, _), w in zip(Y, blocks, outer[digit]) if a != w)
        assert len(changed) == errors
        trace.append((digit, p, changed, tuple(e for _, e in blocks)))
        residues = [a+m*c for a, c in zip(residues, digit)]
        received = [(v-c)//2 for v, c in zip(received, encode(digit))]
        m *= 2
    return tuple(a if a < m//2 else a-m for a in residues), trace


def stress():
    # A single integer perturbation, fixed before decoding. Each bit plane
    # adds a valid nonzero inner word at four points. Centering preserves
    # these four low planes even under floor division of negative errors.
    offsets = [0]*J
    for t in range(b):
        for i in range(2*t, 2*t+4):
            for j, c in enumerate(inner[t+1]):
                offsets[i*L+j] += c << t
    offsets = [(v+8) % 16-8 for v in offsets]
    # In each remaining block flip five of the eight bits separating
    # a symbol from its translate by one, at three arguments, every round.
    for i in (10, 11):
        for z in range(3):
            for f in (1, 3, 5, 7, 9):
                offsets[i*L+z*q+f] = -1
    return offsets


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    assert (d, q, L, J) == (4, 16, 256, 3072)
    assert D == (0, 6, 7, 0, 1)
    signs = list(product((-1, 1), repeat=d))
    layouts = {tuple(a*b for a, b in zip(s, raw(t))) for s, t in product(signs, repeat=2)}
    assert layouts == set(product((-2, 2), repeat=d)) | {
        tuple(a if i == j else 0 for i in X) for j in X for a in (-4, 4)}
    words = {u: encode(u) for u in sorted(layouts)}
    binary = [tuple(v % 2 for v in encode(u)) for u in outer]
    assert binary == [tuple(v for a in symbols for v in inner[a]) for symbols in outer.values()]
    distances = [min(distance(a, b) for a, b in combinations(book, 2))
                 for book in (inner.values(), binary, words.values())]
    assert distances == [104, 1328, 1376]
    print('minimum distances (inner, binary inputs, signed row sums)', distances)

    sparse = [-1, 2, -4]+[0]*(J-3)
    dense = stress()
    counts = [sum(v != 0 for v in offsets) for offsets in (sparse, dense)]
    assert counts == [J//1000, 1614]
    for u, g in words.items():
        for offsets in (sparse, dense):
            recovered, trace = reconstruct([v+c for v, c in zip(g, offsets)])
            assert recovered == u
            for t, (digit, p, changed, errors) in enumerate(trace):
                assert digit == tuple((a >> t) & 1 for a in u)
                if offsets is dense:
                    assert changed == tuple(Y[2*t:2*t+4])
                    assert errors == (0,)*10+(3, 3)
                else:
                    assert not changed and not any(errors)
            if u == (2, 2, 2, -2):
                assert [row[1] for row in trace] == [(), (6,), (0, 2, 3, 1), (0, 2, 3, 1)]
    print('recovered', len(words), 'signed row sums at both error counts', counts)
    print('stress beyond J/1000, four wrong outer symbols per digit at changing points')
