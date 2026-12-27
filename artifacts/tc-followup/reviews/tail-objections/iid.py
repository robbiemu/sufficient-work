"""Exact finite checks for the identical-law tensor bound and extremal examples."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod


def tensor_factors():
    for d in (2, 3, 4, 16, 64, 257):
        for k in (2, 3, 4, 8, 16):
            factors = [F((2*j + 3)*(2*j + 2), 2*j*(2*j + d + 4)) for j in range(1, k)]
            for j, factor in enumerate(factors, 1):
                assert factor >= F(j + 1, j*d)
            lower = prod(factors)
            assert lower >= F(k, d**(k - 1))
            # An unreflected simplex has a genuinely asymmetric common law.
            def moment(m):
                return (1 + d*F(-1, d)**m) / (d+1)
            assert moment(2*k + 1) >= lower * moment(3) >= 0
            odd_weight = d**k * moment(2*k + 1) - k*d * moment(3) + (k-1)*moment(1)
            assert odd_weight >= 0
            if k == 2:
                a = F(999, 1000)
                kappa = d*d*moment(4)
                h = (1 - (kappa - 1)/(d*a*a - 1)) / d
                assert h <= F(1, d)
                upper = (moment(4) - 2*h/d + h*h) / ((1+a)*(a*a-h)**2)
                assert upper == (kappa - 1) / ((1 + a)*((d*a*a - 1)**2 + kappa - 1))
                assert moment(5) - 2*h*moment(3) + h*h*moment(1) >= 0
    print("Odd tensor factors and asymmetric simplex moments checked through k=16")


def tensor_lifts():
    d = 3
    tetrahedron = [row for row in product((-1, 1), repeat=d) if prod(row) == 1]
    previous = {key: F(sum(prod(row[i] for i in key) for row in tetrahedron), 4)
                for key in product(range(d), repeat=3)}
    assert all(sum(previous[i, i, j] for i in range(d)) == 0 for j in range(d))
    for j in (1, 2):
        order = 2*j + 3
        pairs = list(combinations(range(order), 2))
        current = {}
        for key in product(range(d), repeat=order):
            terms = (previous[tuple(x for pos, x in enumerate(key) if pos != a and pos != b)]
                     for a, b in pairs if key[a] == key[b])
            current[key] = sum(terms, F(0)) / len(pairs)
        ratio = F(2*j*(2*j+d+4), order*(order-1))
        for key, value in previous.items():
            assert sum(current[(i, i) + key] for i in range(d)) == ratio*value
        assert sum(x*x for x in current.values()) == ratio*sum(x*x for x in previous.values())
        previous = current
    print("Traceless tetrahedral third tensor, exact lifts to orders 5 and 7")


def field_tables(degree, modulus):
    size = 1 << degree

    def multiply(a, b):
        out = 0
        while b:
            if b & 1:
                out ^= a
            a <<= 1
            if a & size:
                a ^= modulus
            b >>= 1
        return out

    table = [[multiply(a, b) for b in range(size)] for a in range(size)]
    traces = []
    for value in range(size):
        if value:
            assert sorted(table[value]) == list(range(size))
        power = value
        result = 0
        for _ in range(degree):
            result ^= power
            power = table[power][power]
        assert result in (0, 1) and power == value
        traces.append(result)
    assert traces[1] == 1
    return table, traces


def unbiased_bases(degree, modulus):
    field, traces = field_tables(degree, modulus)
    q = len(field)
    d = 2*q

    def form(a, x, y):
        x0, tx = x % q, x // q
        y0, ty = y % q, y // q
        ax, ay = traces[field[a][x0]], traces[field[a][y0]]
        return traces[field[field[a][a]][field[x0][y0]]] ^ (ax & ay) ^ (tx & ay) ^ (ty & ax)

    masks = []
    for a in range(q):
        assert all(form(a, x, x) == 0 for x in range(d))
        pairs = [(1 << i) | (1 << j) for i, j in combinations(range(degree+1), 2)
                 if form(a, 1 << i, 1 << j)]
        quadratic = [sum((x & pair) == pair for pair in pairs) % 2 for x in range(d)]
        assert all(quadratic[x ^ y] ^ quadratic[x] ^ quadratic[y] == form(a, x, y)
                   for x in range(d) for y in range(d))
        masks.append(sum(value << x for x, value in enumerate(quadratic)))
    linear = [sum(((h & x).bit_count() % 2) << x for x in range(d)) for h in range(d)]
    assert linear[0] == 0 and all(mask.bit_count()*2 == d for mask in linear[1:])
    cross = 0
    for first, second in combinations(masks, 2):
        for mask in linear:
            signed_sum = d - 2*(first ^ second ^ mask).bit_count()
            assert signed_sum*signed_sum == d
            cross += 1
    assert cross == d*comb(q, 2)
    print("Real bases", d, q + 1, "cross quadratic-character sums", cross)
    return d, q+1


def collision_model(d, bases, cap):
    eta = (cap - 1) / (d - 1)
    assert F(1, bases) <= eta <= 1
    probabilities = [eta/d, eta*(1 - F(1, d)), 1-eta]
    normalized_squares = [d, 0, 1]
    assert sum(probabilities) == 1
    assert sum(p*x for p, x in zip(probabilities, normalized_squares, strict=True)) == 1
    assert sum(p*x*x for p, x in zip(probabilities, normalized_squares, strict=True)) == cap
    negative_atom = eta/(2*d)
    upper = (cap - 1)/(2*((d-1)**2 + cap - 1))
    ratio = negative_atom / upper
    assert ratio == 1 - (d-cap)/(d*(d-1))
    print("Fourth cap", d, cap, "negative atom", negative_atom, "endpoint ratio", ratio)


def icosahedral_lines():
    # A pair (a,b) represents a + b*phi, where phi^2 = phi + 1.
    zero, one, phi = (0, 0), (1, 0), (0, 1)

    def multiply(x, y):
        a, b = x
        c, e = y
        return (a*c + b*e, a*e + b*c + b*e)

    def dot(left, right):
        terms = [multiply(x, y) for x, y in zip(left, right, strict=True)]
        return tuple(map(sum, zip(*terms, strict=True)))

    lines = []
    for sign in (-1, 1):
        lines.extend([(zero, one, (0, sign)), (one, (0, sign), zero), (phi, zero, (sign, 0))])
    norm = dot(lines[0], lines[0])
    for i, row in enumerate(lines):
        assert dot(row, row) == norm
        for other in lines[:i]:
            value = dot(row, other)
            assert tuple(5*x for x in multiply(value, value)) == multiply(norm, norm)
    columns = list(zip(*lines, strict=True))
    for i, left in enumerate(columns):
        for j, right in enumerate(columns):
            assert dot(left, right) == (tuple(2*x for x in norm) if i == j else zero)
    d, n = 3, 6
    cap = d*d*(F(1, n) + F(n-1, n)*F(1, 5)**2)
    assert cap == F(9, 5) == F(3*d, d+2)
    assert F(1, 2*n) == (cap-1)/(2*((d-1)**2+cap-1))
    print("Icosahedral lines", d, n, "fourth cap", cap, "sharp adverse atom", F(1, 2*n))


if __name__ == "__main__":
    assert __debug__
    tensor_factors()
    tensor_lifts()
    for degree, modulus in [(1, 0b11), (3, 0b1011), (5, 0b100101)]:
        dimension, count = unbiased_bases(degree, modulus)
        collision_model(dimension, count, F(3))
    icosahedral_lines()
