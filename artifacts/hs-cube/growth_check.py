"""Finite controls for growth.md. Run python3 -B artifacts/hs-cube/growth_check.py.

The generator list is prescribed. No selector or second-moment test is run.
"""

from itertools import combinations, product


def walsh(values):
    """In-place unnormalized Walsh transform."""
    step = 1
    while step < len(values):
        for base in range(0, len(values), 2 * step):
            for j in range(base, base + step):
                x, y = values[j], values[j + step]
                values[j], values[j + step] = x + y, x - y
        step *= 2
    return values


def phase(a, s):
    half = (s.bit_length() - 1) // 2
    return ((a >> half) & a).bit_count() % 2


def row(p, s):
    # Equation (3) of triples.md with four b values, so F(b) = [b = 3].
    a, u = p
    f = phase(a, s)
    return [(-1)**(((a & w).bit_count() + (u & b).bit_count() + f*(b == 3)) % 2)
            for b in range(4) for w in range(s)]


def triple_word(triple, s):
    return [x*y*z for x, y, z in zip(*(row(p, s) for p in triple))]


def spectrum(triple, s):
    """Return all nonzero raw responses. Summing over w forces group a."""
    (a1, u1), (a2, u2), (a3, u3) = triple
    a, u = a1 ^ a2 ^ a3, u1 ^ u2 ^ u3
    if sum(phase(i, s) for i in (a1, a2, a3, a)) % 2 == 0:
        return {(a, u): 4*s}
    # The Walsh transform of (1, 1, 1, -1) equals twice itself.
    return {(a, u ^ v): (-2 if v == 3 else 2)*s for v in range(4)}


def small():
    s = 4
    table = {p: row(p, s) for p in product(range(s), range(4))}
    for triple in combinations(table, 3):
        z = triple_word(triple, s)
        direct = {p: sum(x*y for x, y in zip(z, word)) for p, word in table.items()}
        assert spectrum(triple, s) == {p: v for p, v in direct.items() if v}
    print("order 16 signed spectra passed all 560 triples")


def matched_bits():
    # Summation over the second input field forces the first output field.
    for a, f in product(range(16), (4, 8)):
        parity = sum(phase(x, 16) for x in (a, a ^ 1, a ^ f, a ^ 1 ^ f)) % 2
        assert parity == (f == 4)
        peaks = [16*abs(z) for z in walsh([(-1)**(parity*phase(x, 16))
                                           for x in range(16)]) if z]
        assert peaks == ([64]*16 if f == 4 else [256])
    print("order 256 matched and unmatched second differences passed")


def check_group(word, response, group, s):
    # Directly check the four signed values. Parseval excludes any others.
    assert set(response) == {(group, u) for u in range(4)}
    for p, v in response.items():
        assert abs(v) == 32768
        assert v == sum(x*y for x, y in zip(word, row(p, s)))
    assert sum(v*v for v in response.values()) == (4*s)**2


def growth():
    s, h, K, r = 1 << 14, 256, 1, 16
    n, t, b = 4*s, r+1, 2*(r+2)*K
    N, D = 1 << t, t*h
    anchor = (0, 0)
    generators = [(1 << j, 0) for j in range(14)] + [(0, 1), (0, 2), (129, 0)]
    assert len(set(generators) | {anchor}) == t+1 and n == h*h
    assert all(x == 1 for x in row(anchor, s))
    codes = [0]*n
    for bit, p in enumerate(generators):
        for j, x in enumerate(row(p, s)):
            if x < 0:
                codes[j] |= 1 << bit

    def correlations(weights):
        hist = [0]*N
        for code, weight in zip(codes, weights):
            hist[code] += weight
        return walsh(hist)

    # Each input has weight 1/sqrt(size) on its support. Compare squares.
    first, second = [correlations(int((j % s) & mask == 0) for j in range(n))
                     for mask in (2, 1)]
    size = n//2
    assert first[0] == second[0] == size
    assert first[2] == second[1] == size  # Each input alone misses a label.
    # All labels with the same highest bit use the same witness in (1).
    least = min((size - abs(first[i] if i == 1 else second[i]))//2 for i in range(1, N))
    assert least == 8192 and least**2 > b*b*size
    print("nonempty labels", N-1, "minimum selected mismatches", least, "of", size)

    prior = ((12, 0), (13, 0), (140, 0))
    old = triple_word(prior, s)
    response = spectrum(prior, s)
    check_group(old, response, 141, s)
    forbidden = set(prior) | {p for p, v in response.items() if 3*abs(v) > n}
    assert len(forbidden) == 7 and forbidden.isdisjoint(generators + [anchor])

    # At y = anchor and tau = 1/3, test the prior word and all forbidden rows.
    assert 12*D <= n and 1 + 16*(t+1)*(len(forbidden)+1)*9 <= n
    unsafe = bytearray(N)
    for p in [None, *sorted(forbidden)]:
        values = correlations(old if p is None else row(p, s))
        for i, v in enumerate(values):
            if 6*abs(v) > n:
                unsafe[i] = 1
    # Removing the highest bit gives the preceding prefix along this path.
    for i in range(1, N):
        unsafe[i] |= unsafe[i ^ (1 << (i.bit_length()-1))]
    assert sum(unsafe) == 16384 < N//4
    bias = correlations([1]*n)
    label = (1 << 16) + 129
    assert not unsafe[0] and not unsafe[label] and bias[label] == 32768 > 4*D
    print("unsafe labels", sum(unsafe), "of", N, "safe pair", 0, label, "bias", bias[label])

    current = anchor
    for bit, p in enumerate(generators):
        if label & (1 << bit):
            triple = (anchor, current, p)
            response = spectrum(triple, s)
            peak = max(map(abs, response.values()))
            if peak < n-2*h:
                break
            # This path needs only exact, positively oriented replacements.
            assert list(response.values()) == [n]
            current = next(iter(response))
    else:
        raise AssertionError("no failed replacement")
    assert triple == ((0, 0), (1, 0), (128, 0))
    new = triple_word(triple, s)
    check_group(new, response, 129, s)
    assert forbidden.isdisjoint(set(triple) | set(response))
    cross = sum(x*y for x, y in zip(old, new))
    assert cross == 0
    print("first failure", triple, "heavy groups 141 and 129, both peaks", peak, "cross", cross)


def rank(rows, width):
    """Binary row rank modulo the all-ones vector, with all-positive anchor."""
    basis = {}
    for x in rows:
        if x & 1:
            x ^= (1 << width) - 1
        while x:
            pivot = x.bit_length()
            if pivot not in basis:
                basis[pivot] = x
                break
            x ^= basis[pivot]
    return len(basis)


def panels():
    # e = 3, with quadratic monomials a0*a1, a0*a2, a1*a2.
    d = 64
    W = [sum(((i & j).bit_count() % 2) << j for j in range(d)) for i in range(d)]
    rows = []
    for a, b, sign in product(range(8), range(8), range(2)):
        f = sum((a & mask == mask) << j for j, mask in enumerate((3, 5, 6)))
        left = W[8*a + b]
        right = W[8*a + (b ^ f)] ^ (sign*((1 << d)-1))
        rows.append(left | (right << d))
    assert rows[0] == 0 and all((x ^ y).bit_count() == d for x, y in combinations(rows, 2))
    ranks = (rank((x % (1 << d) for x in rows), d), rank((x >> d for x in rows), d),
             rank(rows, 2*d))
    assert ranks == (6, 6, 10)
    print("order 128 panel and global ranks", *ranks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    small()
    matched_bits()
    growth()
    panels()
