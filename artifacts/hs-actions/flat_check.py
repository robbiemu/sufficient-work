"""Exact finite checks for flat.md. Tested on CPython 3.15.2, standard library.

Run python3 -B artifacts/hs-actions/flat_check.py with assertions enabled.
Dense Walsh sums on b and x, butterflies on j. Every mask repeats each
(j,b) sign on all n values of x. No N by N allocation or probe simulation.
Each active index has the same oriented public coefficients, checked below.
The tests cover all private scalar differences at these orders. They do
not measure depth or check the asymptotic decision-tree argument.
"""

from fractions import Fraction
from functools import cache
from math import isqrt


def threshold(N):
    # ln(2) = 2 atanh(1/3). Bound the omitted terms by a geometric sum.
    assert N == 1 << (N.bit_length() - 1)
    lower = sum(Fraction(2, d * 3**d) for d in range(1, 25, 2))
    upper = lower + Fraction(2, 3**25) * Fraction(9, 8)
    scale = 2*N*((4*N).bit_length() - 1)
    u = isqrt(int(scale*lower))
    assert u*u < scale*lower < scale*upper < (u+1)**2
    return u  # u < U < u+1


def paired(b):
    sign = 1
    while b:
        if b % 4 == 3:
            sign = -sign
        b //= 4
    return sign


def character(i, b):
    return 1 - 2*((i & b).bit_count() % 2)


@cache
def sums(columns):
    return tuple(sum(character(i, b)*c for b, c in enumerate(columns))
                 for i in range(len(columns)))


def transform(values):
    z = list(values)
    d = 1
    while d < len(z):
        for start in range(0, len(z), 2*d):
            for j in range(start, start+d):
                z[j], z[j+d] = z[j]+z[j+d], z[j]-z[j+d]
        d *= 2
    return z


def peak(row):
    return max(map(abs, row))


def public_pairs(n, B, T, off):
    """Build a menu of (outer signs, first sums, second sums) by magnitude."""
    k, K = n.bit_length()-1, B.bit_length()-1
    g = tuple(map(paired, range(n)))
    full = tuple(map(paired, range(B)))
    assert set(map(abs, sums(g))) == {isqrt(n)}
    assert set(map(abs, sums(full))) == {isqrt(B)}
    menu = {}

    def pair(pattern, h):
        left = sums(g)
        right = sums(tuple(-c if x < 4**h else c for x, c in enumerate(g)))
        assert {abs(a-b) for a, b in zip(left, right)} == {2**(h+1)}
        return pattern, left, right

    for t in range(K//2):
        small = tuple(-c if b % 4 == 0 and b//4 < 4**t else c
                      for b, c in enumerate(off))
        assert set(map(abs, sums(small)[2::4])) == {2**(t+1)}
        assert peak(sums(small)) <= 3*isqrt(B)
        for h in range(k//2+1):
            menu.setdefault(2**(2+t+h), pair(small, h))
    unit = 2*isqrt(B*n)
    assert set(menu) == {1 << e for e in range(2, unit.bit_length())}
    if B == n:
        # Use the original full pairs for digits from 4 sqrt(n) through n.
        for h in range(1, k//2):
            menu[isqrt(n)*2**(h+1)] = pair(full, h)
    count, rem = divmod(T, unit)
    return [pair(full, k//2)]*count + [menu[d] for d in sorted(menu) if rem & d]


def outer_weights(n, B, K, Q, off, pairs):
    # Order of masks throughout is list zero, list one, public fallback.
    plus = (1,)*B
    flip = (-1, -1) + plus[2:]
    masks = [[flip if j//(2*K) == r else plus for j in range(Q)]
             for r in (0, 1)] + [[plus]*Q]
    assert n*sum(a != b for s, t in zip(*masks[:2]) for a, b in zip(s, t)) == 8*n*K
    sigma = [off]*Q
    for l, (pattern, _, _) in enumerate(pairs, Q//4):
        sigma[2*l:2*l+2] = [pattern]*2

    @cache
    def weights(pattern, mask):
        column = sums(tuple(a*b for a, b in zip(pattern, mask)))
        assert peak(column) <= 3*isqrt(B)
        return column

    return [[weights(s, m) for s, m in zip(sigma, mask)] for mask in masks]


def active_template(w, pairs, K):
    """Remove the private slots after checking all three sets of coefficients."""
    Q = len(w[0])
    for r, row in enumerate(w):
        assert row[:4*K] == [-4 if j//(2*K) == r else 0 for j in range(4*K)]
        assert not any(row[4*K:Q//2])
        assert row[Q//2:] == w[2][Q//2:]
        assert not any(row[Q//2+2*len(pairs):])
    public = []
    for l, (_, left, right) in enumerate(pairs, Q//4):
        weight = w[2][2*l]
        assert weight == w[2][2*l+1] != 0
        signs = [1 if weight*(a-b) > 0 else -1 for a, b in zip(left, right)]
        for block in (left, right):
            public.append(tuple(weight*s*x for s, x in zip(signs, block)))
    return [row[:4*K] for row in w], public


def check_active(n, K, Q, T, u, template):
    weights, public = template
    base = []
    for row in zip(*public):
        z = [0]*Q
        z[Q//2:Q//2+len(row)] = row
        base.append(z)
    responses = [transform(z) for z in base]
    # Even rows are safe for arbitrary private tables. On odd rows each
    # equal pair cancels, and two actual public outputs attain opposite peaks.
    tests = (1, Q//2+1)
    offsets = {tuple(row[a] for a in tests) for row in responses}
    assert offsets == {(T, -T)}
    first, second = offsets.pop()
    even_bound = max(sum(map(abs, w)) for w in weights)*n
    for row in responses:
        assert peak(row[1::2]) == T
        assert peak(row[::2]) + even_bound <= T
    for w in weights:
        assert w[::2] == w[1::2]
    # Every slot, either list, either side, every possible scalar change.
    # Zero coefficients protect both other masks, including the fallback.
    for j in range(4*K):
        owner = j//(2*K)
        for r, w in enumerate(weights):
            for delta in range(-2*n, 2*n+1, 2):
                observed = peak((first + character(tests[0], j)*w[j]*delta,
                                 second + character(tests[1], j)*w[j]*delta))
                assert observed == T + (4*abs(delta) if r == owner else 0)
                assert (observed > u) == (r == owner and delta != 0)

    def evaluate(blocks):
        result = []
        for w in weights:
            rows = []
            for z, values in zip(base, zip(*blocks)):
                row = z.copy()
                row[:4*K] = [c*x for c, x in zip(w, values)]
                rows.append(transform(row))
            result.append(rows)
        return result

    # Recompute all outputs for Walsh and for distinct column signings.
    # Changing all four copies preserves the odd responses but can move
    # even responses. Changing one physical copy instead forces a failure.
    common = [sums((1,)*n)]*(4*K)
    sources = [sums(tuple(-1 if code >> x & 1 else 1 for x in range(n)))
               for code in range(1, K+1)]
    mixed = [sources[j//2 % K] for j in range(4*K)]
    center = evaluate(common)
    varied = evaluate(mixed)
    assert center[2] == varied[2] == responses
    for r in (0, 1):
        assert center[r] != varied[r]
        for rows in (center[r], varied[r]):
            assert max(map(peak, rows)) == T
            assert all(a[1::2] == b[1::2] for a, b in zip(rows, responses))
    for before, after, baseline, shift in ((common, mixed, center, 8),
                                           (mixed, common, varied, -8)):
        changed = before.copy()
        changed[0] = after[0]  # Only column zero changes sign in this block.
        flipped = evaluate(changed)
        assert flipped[1:] == baseline[1:]
        assert [max(map(peak, rows)) for rows in flipped] == [T+8, T, T]
        for row in flipped[0]:
            assert [row[a] for a in tests] == [T+shift, -T+shift]


def run(n, p):
    B = n**p
    K = B.bit_length()-1
    Q = 1 << (1024*K-1).bit_length()
    N = B*n*Q
    u = threshold(N)
    T = 4*((u-1)//4)
    assert T+1 <= u <= T+4
    off = tuple(paired(b//4) for b in range(B))
    pairs = public_pairs(n, B, T, off)
    assert max(2*K, len(pairs)) <= Q//4
    weights = outer_weights(n, B, K, Q, off, pairs)
    if n == B == 4:
        assert (Q, N, u, T, len(pairs)) == (2048, 32768, 878, 876, 110)
    phases = list(map(paired, range(Q)))
    q = isqrt(n)
    inactive = set()
    template = None
    for i in range(B):
        w = [[column[i] for column in mask] for mask in weights]
        if i % 4 == 2:
            current = active_template(w, pairs, K)
            if template is None:
                template = current
            assert current == template
        else:
            # Same row sums at every y. Use the fallback to fix the
            # row orientations once before testing any mask.
            eps = [s if c >= 0 else -s for s, c in zip(phases, w[2])]
            for row in w:
                inactive.add(tuple(s*c*q for s, c in zip(eps, row)))
    maximum = max(peak(transform(z)) for z in inactive)
    assert maximum <= T
    check_active(n, K, Q, T, u, template)
    print(n, B, N, 8*n*K, u, maximum, T, T+8)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print('n B N distance floor(U) inactive diagonal changed')
    for n, p in [(4, 1), (16, 1), (4, 3), (64, 1), (16, 2)]:
        run(n, p)
