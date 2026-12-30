"""Run python3 -B artifacts/hs-actions/threshold_check.py with assertions.

Count vector comparisons and order-n blocks per comparison. Each oracle
reply uses only the first outer Walsh row (all plus). Dense inner sums,
fixture construction and audits are outside these counts. No order-nR
matrix, scalar-probe simulation or timing claims.
"""

from fractions import Fraction
from functools import cache
from math import isqrt


def cap_floor(N):
    # ln(2) = 2 atanh(1/3), with a geometric upper bound on the tail.
    assert N == 1 << (N.bit_length()-1)
    lo = sum(Fraction(2, d*3**d) for d in range(1, 25, 2))
    hi = lo + Fraction(2, 3**25)*Fraction(9, 8)
    scale = 2*N*((4*N).bit_length()-1)
    u = isqrt(int(scale*lo))
    assert u*u < scale*lo < scale*hi < (u+1)**2
    return u


def bent(x):
    s = 1
    while x:
        if x % 4 == 3:
            s = -s
        x //= 4
    return s


@cache
def sums(columns):
    assert set(columns) <= {-1, 1}
    return tuple(sum((-1)**((i & j).bit_count() % 2)*s
                     for j, s in enumerate(columns)) for i in range(len(columns)))


@cache
def pair(n, d):
    """Two column-signed Walsh blocks with difference magnitude 2d on a prefix."""
    if d*d <= n:
        capacity = n
        g = tuple(map(bent, range(n)))
        h = tuple(-s if j < d*d else s for j, s in enumerate(g))
    else:
        capacity = (n//d)**2
        g = tuple(bent(j % capacity) for j in range(n))
        h = tuple(-s for s in g)
    left, right = sums(g), sums(h)
    assert all(abs(a-b) == 2*d*(i < capacity)
               for i, (a, b) in enumerate(zip(left, right)))
    return capacity, left, right


def digit(n, d, rows, sign):
    """Emit four blocks per chunk. Permute, orient and add or cancel two pairs."""
    capacity, left, right = pair(n, d)
    for start in range(0, len(rows), capacity):
        selected = rows[start:start+capacity]
        chosen = set(selected)
        perm = selected + [i for i in range(n) if i not in chosen]
        assert sorted(perm) == list(range(n))
        quad = [None]*n
        for i, a, b in zip(perm, left, right, strict=True):
            s = sign if a >= b else -sign
            t = s if i in chosen else -s
            quad[i] = (s*a, -s*b, t*a, -t*b)
            assert sum(quad[i]) == 4*sign*d*(i in chosen)
        yield from zip(*quad)


def recover(n, compare):
    """The decoder sees only positive overload flags."""
    signs = [1 if flag else -1 for flag in compare([1]*n, [0]*n)]
    prefix = [0]*n

    def test(trials):
        thresholds = [max(0, b-1) for b in trials]
        for i, flag in enumerate(compare(signs, thresholds)):
            if trials[i] and flag:
                prefix[i] = trials[i]

    powers = [1 << h for h in range(n.bit_length())]
    for d in powers:
        test([d if p == d//2 else 0 for p in prefix])
    for d in reversed(powers[:-1]):
        test([p+d if 2*d <= p < n else 0 for p in prefix])
    return [s*p for s, p in zip(signs, prefix)]


def fixtures(n):
    # Spikes, intermediate supports and flat magnitudes, then mixed magnitudes.
    for h in range((n.bit_length()+1)//2):
        yield tuple(bent(j % (4**h)) for j in range(n))
    yield (-1,) + (1,)*(n-1)
    yield tuple(1 if (j*j+3*j+1) % 17 < 8 else -1 for j in range(n))


def run(n):
    k, q = n.bit_length()-1, isqrt(n)
    R = 1 << (1024*k-1).bit_length()
    u = cap_floor(n*R)
    T = 4*(u//4)
    rows = list(range(n))
    copies, rem = divmod(T//4, q)
    bias = list(digit(n, q, rows, 1))*copies
    for h in range(k//2):
        if rem & (1 << h):
            bias.extend(digit(n, 1 << h, rows, 1))
    assert all(sum(row) == T for row in zip(*bias))
    padding = sums((1,)*n), sums((-1,)*n)
    assert all(a+b == 0 for a, b in zip(*padding))
    counts = []

    def compare(signs, thresholds):
        assert all(0 <= t <= 2*abs(a) for a, t in zip(y, thresholds, strict=True))
        assert sum(t*t for t in thresholds) <= 4*n*n
        signal = [s*a for s, a in zip(signs, y, strict=True)]
        blocks = [signal]*4 + bias
        for h in range(k+1):
            d = 1 << h
            active = [i for i, t in enumerate(thresholds) if t & d]
            assert len(active) <= 4*(n//d)**2
            blocks.extend(digit(n, d, active, -1))
        counts.append(len(blocks))
        assert len(blocks) <= R and (R-len(blocks)) % 2 == 0
        # Each omitted pair of padding blocks contributes exactly zero.
        raw = list(map(sum, zip(*blocks, strict=True)))
        assert raw == [T+4*(a-t) for a, t in zip(signal, thresholds)]
        flags = [v > u for v in raw]
        assert flags == [a > t for a, t in zip(signal, thresholds)]
        return flags

    for cases, columns in enumerate(fixtures(n), 1):
        source = sums(columns)
        y = [(-1)**i*source[(3*i+1) % n] for i in rows]
        assert sum(a*a for a in y) == n*n
        assert recover(n, compare) == y
        assert len(counts) == cases*(2*k+2)

    # Separate boundary test outside the search counts. Four rows of size n/2
    # allow threshold n on each. A digit of size n reaches only one row.
    y = sums(tuple(bent(j % 4) for j in rows))
    assert not any(compare([1]*n, [2*abs(a) for a in y]))
    assert counts.pop() == 4+len(bias)+16
    print(n, R, u, T, cases, len(counts)//cases, len(bias), max(counts))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print('n R floor(U) T cases calls/case bias_blocks max_nonpadding_blocks')
    for n in (4, 16, 64, 256):
        run(n)
