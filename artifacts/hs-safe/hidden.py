"""Exact replay of the free first word with hidden columns and public rows.

Run python3 -B artifacts/hs-safe/hidden.py. Small orders use proxy widths.
Only the last check uses the balanced formula, without building those tables.
"""

from fractions import Fraction
from itertools import product
from math import ceil, isqrt
from random import Random


def walsh(a, b):
    return (-1)**(a & b).bit_count()


def phase(n):
    sign = 1
    while n:
        if n % 4 == 3:
            sign *= -1
        n //= 4
    return sign


def prefix_bound(h):
    # Each aligned length 2^i contributes at most 2^ceil(i/2).
    return sum(1 << ((i+1)//2) for i in range(h.bit_length()) if h & (1 << i))


def select(B, t, k, batch):
    """Only batch can access raw cells (a,y,j). Physical column 0 is the anchor."""
    d = B*t
    N, rem = divmod(k, t)
    q = ((k-1)//t).bit_length()
    P = 1 << q
    assert 1 <= k <= d//2 and P <= B//2
    cache = {}

    def read(cells):
        new = [cell for cell in cells if cell not in cache]
        if new:
            cache.update(batch(new))

    def bit(i, j):
        a = 1 << i
        ratio = cache[a, 0, j]*cache[0, 0, j]*cache[a, 0, 0]*cache[0, 0, 0]
        return int(ratio < 0)

    read((a, y, 0) for a in range(B) for y in range(t))
    live = list(range(1, d))
    # Keep just the high-bit prefix of B/2, then read all low bits together.
    for i in reversed(range(q, B.bit_length()-1)):
        read((a, 0, j) for j in live for a in (0, 1 << i))
        live = [j for j in live if bit(i, j) == ((B//2) >> i & 1)]
    read((1 << i, 0, j) for j in live for i in range(q))
    blocks = [[] for _ in range(P)]
    for j in live:
        r = sum(bit(i, j) << i for i in range(q))
        blocks[r].append(j)
    assert all(len(block) == t for block in blocks)
    read((0, r % t, j) for r in range(N) for j in blocks[r])
    word = {}
    for r in range(N):
        sign = phase(r//t)
        word.update((j, sign*cache[0, r % t, j]) for j in blocks[r])
    if rem:
        word.update((j, 1) for j in blocks[N][:rem])
    return blocks, word


def fixture(B, t, seed, vary=()):
    rng = Random(seed)
    layout = list(product(range(B), range(t)))
    rng.shuffle(layout)
    anchor = layout[0][0]
    signs = [[rng.choice((-1, 1)) for _ in range(t)] for _ in range(B)]
    private = []
    for b in range(B):
        rows = rng.sample(range(t), t)
        cols = rng.sample(range(t), t)
        left = [rng.choice((-1, 1)) for _ in rows]
        right = [rng.choice((-1, 1)) for _ in cols]
        # Include rectangular switches before permuting and signing the tables.
        A = [[walsh(i, j) for j in range(t)] for i in range(t)]
        if t >= 16 and b % 2:
            for i, j in product(range(4), range(0, t, 4)):
                A[i][j] *= -1
        A = [[left[y]*right[h]*A[i][j] for h, j in enumerate(cols)]
             for y, i in enumerate(rows)]
        if (b ^ anchor) in vary:
            A = [[x*s for x, s in zip(row, A[1])] for row in A]
        for y, z in product(range(t), repeat=2):
            assert sum(x*s for x, s in zip(A[y], A[z])) == t*(y == z)
        private.append(A)

    def raw(a, y, j):
        b, h = layout[j]
        return signs[a][y]*walsh(a, b)*private[b][y][h]

    return raw, layout, private


def check(B, t, k, raw, layout):
    d = B*t
    logB = B.bit_length()-1
    N, rem = divmod(k, t)
    q = ((k-1)//t).bit_length()
    P = 1 << q
    transcript = []

    def batch(cells):
        answers = [(cell, raw(*cell)) for cell in cells]
        transcript.append(answers)
        return answers

    blocks, word = select(B, t, k, batch)
    anchor = layout[0][0]
    assert len(word) == k and 0 not in word and set(word.values()) <= {-1, 1}
    for r, block in enumerate(blocks):
        assert {layout[j] for j in block} == {(anchor ^ (B//2+r), h) for h in range(t)}
        assert sum(j in word for j in block) == min(t, max(0, k-r*t))

    copies = t*(N-(N+t-1)//t)
    stages = [d, 2*(d-1)] + [d >> i for i in range(1, logB-q)] + [q*P*t, copies]
    assert list(map(len, transcript)) == [n for n in stages if n]
    cells = [cell for stage in transcript for cell, value in stage]
    extra = 3*d-2+(q-2)*P*t+copies
    assert len(set(cells)) == len(cells) == d+extra
    off = sum(j != 0 and j not in word for a, y, j in cells)
    assert off == extra-((logB+1)*k+copies)

    # Separate full-table verification, outside the selector and its transcript.
    peak = 0
    for a, y in product(range(B), range(t)):
        h = (N+t-1-y)//t
        expected = t*abs(sum(phase(i)*walsh(a, i*t+y) for i in range(h)))
        whole = sum(raw(a, y, j)*word[j] for block in blocks[:N] for j in block)
        assert abs(whole) == expected <= t*prefix_bound(h)
        value = sum(raw(a, y, j)*s for j, s in word.items())
        assert abs(value-whole) <= rem
        peak = max(peak, abs(value))
    assert max(0, peak-rem)**2 <= 9*t*t*((N+t-1)//t)
    return transcript, word, peak, off


def variable_products():
    B, t, k = 64, 4, 53
    vary = (1, 2, 32, 34)  # Two discarded blocks and two copied at y=0,2.
    raw, layout, private = fixture(B, t, 20261231, vary)
    base = check(B, t, k, raw, layout)
    products = set()
    for flips in product((-1, 1), repeat=len(vary)):
        for u, s in zip(vary, flips):
            private[layout[0][0] ^ u][1] = [s]*t
        assert check(B, t, k, raw, layout) == base
        products.add(tuple(raw(a, 1, 0)*sum(raw(a, 1, j) for j in range(B*t))
                           for a in range(B)))
    sums = sorted({v[0] for v in products})
    assert len(products) == 16 and len(sums) == 5
    transcript, _, peak, off = base
    print("stages", list(map(len, transcript)), "off beyond anchor", off, "peak", peak)
    print("distinct anchor-normalized all-ones products", len(products), "row (0,1)", sums)


def balanced():
    # Bound ln 2 by 2 atanh(1/3) with a geometric remainder.
    lo = sum(Fraction(2, i*3**i) for i in range(1, 12, 2))
    hi = lo + Fraction(2, 13*3**13)*Fraction(9, 8)
    for e in (128, 256, 512, 1024):
        d = 1 << e
        L = ceil((7+2*e)*lo)
        assert L == ceil((7+2*e)*hi)
        k = d//(8*L**5)
        for t in (2, 1 << ((k.bit_length()-1)//2)):
            N, rem = divmod(k, t)
            assert t*t <= k <= d//2
            # Include either anchor sign and compare with the flat radius 1/16.
            bound = isqrt(9*t*t*((N+t-1)//t))+rem+1
            assert 256*bound**2*2*(e+2)*hi <= d
        print("balanced inequality only, log2 d", e, "L", L)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    bounds = [prefix_bound(h) for h in range(1025)]
    for a in range(1024):
        total = 0
        for i in range(1024):
            total += phase(i)*walsh(a, i)
            assert abs(total) <= bounds[i+1] and bounds[i+1]**2 <= 9*(i+1)
    print("Walsh prefix checks", 1024**2)
    trials = 0
    for B, t in ((8, 1), (32, 2), (64, 4), (32, 8), (32, 16)):
        raw, layout, _ = fixture(B, t, 100*B+t)
        widths = range(t*t, B*t//2+1) if t <= 4 else (t*t-1, t*t, B*t//2-1)
        for k in sorted({1, t, *widths}):
            check(B, t, k, raw, layout)
            trials += 1
    print("proxy widths", trials)
    variable_products()
    balanced()
