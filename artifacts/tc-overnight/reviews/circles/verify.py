"""Independent exact finite checks for the two-circle converse. Standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, isqrt


def rectangle_minimum(d, a, b):
    """Exact cell-set cover. No floor bound, construction, or supplied code in search."""
    def rectangle(x0, y0):
        return sum(1 << ((x % d) * d + y % d)
                   for y in range(y0, y0 + b) for x in range(x0, x0 + a))

    placements = [rectangle(x, y) for y in range(d) for x in range(d)]
    by_cell = [frozenset(mask for mask in placements if mask & (1 << cell))
               for cell in range(d*d)]

    @lru_cache(maxsize=20000)
    def possible(uncovered, spare):
        if not uncovered:
            return True
        if uncovered.bit_count() > spare * a * b:
            return False
        cell = (uncovered & -uncovered).bit_length() - 1
        remainders = sorted({uncovered & ~mask for mask in by_cell[cell]},
                            key=lambda rem: (rem.bit_count(), rem))
        return any(possible(rem, spare - 1) for rem in remainders)

    # Move one rectangle of a nonempty cover to (0,0) by translation.
    rest = ((1 << (d*d)) - 1) ^ rectangle(0, 0)
    for count in range(1, d*d+1):
        if possible(rest, count-1):
            possible.cache_clear()
            return count
    raise AssertionError('trivial tiling missing')


def compare_minima():
    compared = strict = 0
    for d in range(1, 9):
        for a in range(1, d+1):
            for b in range(a, d+1):
                found = rectangle_minimum(d, a, b)
                predicted = max(ceil(F(d, a) * ceil(F(d, b))),
                                ceil(F(d, b) * ceil(F(d, a))))
                assert found == predicted, (d, a, b, found, predicted)
                compared += 1
                strict += found > ceil(F(d*d, a*b))
    print('minimum rectangle counts, side denominators 1..8:', compared,
          'strictly above rounded area:', strict)


def circle(a, b):
    return min((a-b) % 1, (b-a) % 1)


def choose(u, v, M, m, n, h, K, q):
    """Recover a common mode and both private outputs by rounding only."""
    x, y = (m*u) % 1, (n*v) % 1
    if K*q <= M:
        a, b = F(round(K*x) % K, K), F(round(q*y) % q, q)
    else:
        left = ceil(M*(y-h/2))
        start = F(q*left, M)
        p = ceil(F(M, q))
        r = round(((x-start) % 1) * M / q)
        subset = (0, p-1, max(0, min(p-1, r)))
        offset = min(subset, key=lambda i: circle(x, start + F(q*i, M)))
        j = (left + offset) % M
        a, b = F(q*j % M, M), F(j, M)
    i, j = round(m*u-a) % m, round(n*v-b) % n
    return (i+a)/m, (j+b)/n


def phases(centers, width):
    """Endpoints and intervening midpoints in one turn."""
    edges = sorted({(x + s*width/2) % 1 for x in centers for s in (-1, 1)})
    return edges + [((x+y)/2) % 1
                    for x, y in zip(edges, edges[1:] + [edges[0]+1])]


def lookup_tests():
    tests = {'grid': 0, 'step': 0}
    designs = set()
    for M in range(1, 11):
        heights = {F(1, j) for j in range(1, M+1)}
        heights.update(F(i, 2*M) for i in range(2, 2*M+1))
        for H in sorted(heights):
            K, q = floor(M*H), ceil(1/H)
            H0 = max(F(K, M), F(1, q))
            assert H0 <= H and (K, q) == (floor(M*H0), ceil(1/H0))
            g = max(F(q, M), F(1, K))
            m, n = 1 + M % 3, 1 + q % 3
            for h in {H0, H}:
                if (M, h) in designs:
                    continue
                designs.add((M, h))
                if K*q <= M:
                    kind = 'grid'
                    xc, yc = [F(i, K) for i in range(K)], [F(j, q) for j in range(q)]
                else:
                    kind = 'step'
                    xc, yc = [F(i*q, M) % 1 for i in range(M)], [F(j, M) for j in range(M)]
                xs, ys = phases(xc, g), phases(yc, h)
                for x in xs:
                    for y in ys:
                        u, v = (m-1+x)/m, (n-1+y)/n
                        a, b = choose(u, v, M, m, n, h, K, q)
                        assert 2*m*circle(u, a) <= g
                        assert 2*n*circle(v, b) <= h
                        tests[kind] += 1
    print('direct phase lookup, designs:', len(designs), 'tests:', tests)


def five_bits():
    # Numerators of turns over 32. The shared mode and the two signs are independent fields.
    words = {((6*s + 16*i) % 32, (2*s + 16*j) % 32)
             for s in range(8) for i in range(2) for j in range(2)}
    assert len(words) == 32
    cells = {((x+a) % 32, (y+b) % 32)
             for x,y in words for a in range(-3, 3) for b in range(-3, 3)}
    assert len(cells) == 32*32
    # For 32 arbitrary words a first width strictly below 6/32 allows some
    # first direction in at most five modes, each of second width <=6/32.
    assert 5*6 < 32
    print('five-bit sign/rotation code, words:', len(words), 'covered cells:', len(cells))

    # cos(3 pi/16) = sqrt(2 + sqrt(2 - sqrt(2))) / 2.
    den = 10**18
    def sqrt_bounds(lo, hi):
        return F(isqrt(floor(den**2*lo)), den), F(isqrt(floor(den**2*hi))+1, den)
    a, b = sqrt_bounds(2, 2)
    a, b = sqrt_bounds(2-b, 2-a)
    a, b = sqrt_bounds(2+a, 2+b)
    a, b = a/2, b/2
    assert F(1, 2) < a < b < 1
    for case, lo, hi in (('unit', 2-2*b, 2-2*a),
                         ('cap 1', 1-b*b, 1-a*a),
                         ('cap 1/2', F(5, 4)-b, F(5, 4)-a)):
        scale = 10**10
        top = ceil(hi*scale)
        assert floor(lo*scale) == top-1
        print(f'{case} distortion between {(top-1)}/10^10 and {top}/10^10')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    compare_minima()
    lookup_tests()
    five_bits()
