"""Finite hidden-grid diagnostics. Python 3.12, NumPy 2, assertions enabled.

The two search routines take physical responses or scalar entries. Hidden
coordinates are used for fixture setup, the aligned trial and diagnostics.
No transform learning, bank selection or asymptotic timing is attempted.
Report scalar reads of the already dephased matrix in units of n entries.
Fixture generation, one trial product and diagnostics are separate.
"""
from itertools import combinations
from math import isqrt

import numpy as np


def parity(x):
    return (np.bitwise_count(x) & 1).astype(np.int64)


def setup(m, mode):
    q = 1 << m
    x = np.arange(q)
    units = 1 << np.arange(m)
    blocks = np.r_[0, units]
    f = 1 - 2 * parity(x & (x >> (m // 2)) & ((1 << (m // 2)) - 1))
    plus, minus = x[f == 1], x[f == -1]
    W = 1 - 2 * parity(x[:, None] & x)
    sigma = np.tile(x, (q, 1))
    for j in units:
        sigma[j, [0, j]] = [j, 0]
    pi = np.tile(x, (q, 1))
    rng = np.random.default_rng(417 + m)
    for b in blocks:
        if mode == 'swaps':
            if b:
                pi[b, [0, b]] = [b, 0]
        elif mode == 'poison':
            # At m=8 the bad column (0,1) acquires the ordinary label 0.
            # Make all pi_0(e_i) even and pi_0(pair_i) odd exactly for i<4.
            assert m == 8
            if b == 0:
                for i, j in [(1, 10), (6, 7), (12, 13), (24, 67), (129, 130)]:
                    pi[b, [i, j]] = [j, i]
        elif mode == 'wide':
            pairs = units ^ np.roll(units, -1)
            triples = pairs ^ np.roll(units, -2)
            pi[b, pairs], pi[b, triples] = triples, pairs
        elif mode == 'preserve':
            pi[b, plus], pi[b, minus] = rng.permutation(plus), rng.permutation(minus)
        elif mode == 'random':
            pi[b] = rng.permutation(x)
        elif mode == 'reverse':
            selected = plus[:len(minus)]
            pi[b, selected], pi[b, minus] = minus, selected
        else:
            raise ValueError(mode)
        assert np.array_equal(np.sort(pi[b]), x)
    # Y[u,a] = sqrt(q) times the normalized response before physical signs.
    # f(b)=1 for b in B. Only the B summands change from the ideal response.
    Y = np.zeros((q, q), dtype=np.int64)
    Y[0, plus] = q
    Y[:, minus] = -isqrt(q) * f[:, None]
    for b in blocks:
        Y += W[:, sigma[:, b]] * (f[pi[b]] - f)
    if mode in ('poison', 'swaps', 'wide', 'preserve'):
        assert np.array_equal(abs(Y) == isqrt(q), np.broadcast_to(f < 0, Y.shape))
    if mode == 'reverse':
        assert not np.any(abs(Y) == isqrt(q))
    return W, f, sigma, pi, Y, blocks


def physical(W, f, sigma, pi, Y, blocks):
    """Dephase after arranging an ordinary prefix and exceptional suffix."""
    q = len(f)
    n = q*q
    rng = np.random.default_rng(833)
    e = blocks[1:]
    pair = e ^ np.roll(e, -1)
    rows = np.r_[0, q*e + pair, e, 5]  # First row after the panel has g=0.
    # In the first 16 ratio bits z=(b xor 15 xor pair.v, v) off B.
    cols = np.r_[15*q, (15 ^ e)*q, (15 ^ e ^ np.roll(e, 1))*q + e]
    assert not np.isin(cols // q, blocks).any()
    rest = rng.permutation(n)
    rows = np.r_[rows, rest[~np.isin(rest, rows)]]
    rest = rng.permutation(n)
    rest = rest[~np.isin(rest, cols)]
    bad = np.isin(rest // q, blocks)
    cols = np.r_[cols, rest[~bad], rest[bad]]
    u, a = divmod(rows, q)
    b, v = divmod(cols, q)
    phase = np.where(f[:, None] == 1, 1, f)
    ids = np.arange(n)

    def raw(i, j):
        return (W[u[i], sigma[a[i], b[j]]] * phase[a[i], b[j]]
                * W[pi[b[j], a[i]], v[j]])

    cs = raw(0, ids)
    rs = raw(ids, 0) * cs[0]

    def read(i, j):
        read.entries += np.broadcast(i, j).size
        return rs[i] * raw(i, j) * cs[j]

    read.entries = 0
    assert np.all(read(0, ids) == 1) and np.all(read(ids, 0) == 1)
    trial = cs * f[v]
    response = rs * Y[u, a]
    # Independently multiply by the two dense order-q Walsh layers.
    z = np.empty(n, dtype=np.int64)
    z[cols] = cs * trial
    mid = np.take_along_axis(z.reshape(q, q) @ W, pi, axis=1).T * phase
    full = W @ np.take_along_axis(mid, sigma.argsort(axis=1), axis=1).T
    assert np.array_equal(rs * full.ravel()[rows], isqrt(q) * response)
    for i in range(0, n, 4093):
        assert read(i, ids) @ trial == isqrt(q) * response[i]
    parts = u + q*a + n*(f[a] < 0)
    return read, response, parts, b


def independent(code, width, signs):
    """Maximum absolute parity correlation via integer Walsh butterflies."""
    hist = np.bincount(code, minlength=1 << width)
    hist -= 2 * np.bincount(code[signs < 0], minlength=1 << width)
    for bit in range(width):
        d = 1 << bit
        table = hist.reshape(-1, 2*d)
        a, b = table[:, :d], table[:, d:]
        a[:], b[:] = a+b, a-b
    return 2 * abs(hist).max() < len(code)


def response_panel(read, n, indices):
    """Physical-order prefix diagnostic, capped at 64 candidate ratios."""
    code = np.zeros(n, dtype=np.int64)
    ids = np.arange(n)
    anchor = read(indices[0], ids)
    kept = []
    for i in indices[1:65]:
        signs = anchor * read(i, ids)
        if independent(code, len(kept), signs):
            code += (signs < 0).astype(np.int64) << len(kept)
            kept.append(i)
            if 1 << len(kept) == 2*n:
                break
    return code, kept


def rank(values):
    """Binary elimination on packed vectors, removing one top bit per pass."""
    dim = 0
    while values.any():
        hi = values.max()
        values = np.minimum(values, values ^ hi)
        dim += 1
    return dim


def spread(code, basis, b, blocks):
    """Oracle diagnostic. Invert only the b component of ideal linear parts."""
    q = len(np.unique(b))
    n = q*q
    assert rank(basis) == len(basis)
    X = np.arange(2*n)
    z = np.zeros_like(X)
    for i, row in enumerate(basis):
        z += parity(row & X) << i
    names = np.empty(1 << len(basis), dtype=np.int64)
    names[z] = (X % q) ^ 15
    if not np.array_equal(names[z], (X % q) ^ 15):
        return 'undetermined'
    observed = names[code]
    ordinary = ~np.isin(b, blocks)
    assert np.array_equal(observed[ordinary], b[ordinary])
    sizes = [len(np.unique(observed[b == j])) for j in blocks]
    return f'{min(sizes)}..{max(sizes)}/{len(np.unique(observed[~ordinary]))}'


def raw_search(read, n, singleton):
    """Early exit, last representative, first disagreeing physical row."""
    ids = np.arange(n)
    code = np.zeros(n, dtype=np.int64)
    kept = []
    k = n.bit_length() - 1
    for bit in range(k):
        # On these fixtures the first two zero-tag columns always suffice.
        p, r = np.flatnonzero(code == 0)[:2]
        i = np.flatnonzero(read(ids, p) != read(ids, r))[0]
        signs = read(i, ids)
        assert independent(code, bit, signs)
        kept.append(i)
        code += (signs < 0).astype(np.int64) << bit
    counts = np.bincount(code, minlength=n)
    assert 8 * np.count_nonzero(counts) > 7*n
    last = np.full(n, -1)
    np.maximum.at(last, code, ids)
    trials = rejects = 0
    for weight in range(5):
        for support in combinations(range(k), weight):
            c = sum(1 << j for j in support)
            for i, j in combinations(1 << np.arange(k), 2):
                corners = [c, c ^ i, c ^ j, c ^ i ^ j]
                if min(counts[corners]) == 0 or (singleton and max(counts[corners]) > 1):
                    continue
                trials += 1
                signs = read(ids[:, None], last[corners]).prod(axis=1)
                disagree = np.flatnonzero(signs != signs[0])
                if disagree.size:
                    row = disagree[0]
                    if independent(code, k, read(row, ids)):
                        return code, kept, row, trials, rejects
                    rejects += 1
    raise AssertionError('quartets exhausted')


def run(m, mode):
    W, f, sigma, pi, Y, blocks = setup(m, mode)
    root = isqrt(len(f))
    band = (2 * abs(Y) >= root) & (2 * abs(Y) <= 3*root)
    print(m, mode, 'band g=0,g=1', band[:, f > 0].sum(), band[:, f < 0].sum())
    if m != 8:
        return
    get, y, parts, b = physical(W, f, sigma, pi, Y, blocks)
    n = len(y)
    safe = abs(y) <= 2*root
    assert not np.any(abs(y) == 2*root)
    assert np.array_equal(~safe, (parts < n) & (parts % len(f) == 0))
    for name, subset in [('unit', abs(y) == root), ('nonzero', safe & (y != 0)),
                         ('safe', safe), ('band', (2*abs(y) >= root) & (2*abs(y) <= 3*root))]:
        I = np.flatnonzero(subset)
        if not len(I):
            print(' ', name, 'empty')
            continue
        get.entries = 0
        code, kept = response_panel(get, n, I)
        coeff = parts ^ parts[I[0]]
        size = np.bincount(parts[I] // n, minlength=2)
        dim = rank(coeff[I])
        assert dim == len(kept) and get.entries <= 65*n
        print(' ', name, *size, dim, len(kept), spread(code, coeff[kept], b, blocks),
              get.entries // n)
    for single in [False, True]:
        get.entries = 0
        code, kept, extra, trials, rejects = raw_search(get, n, single)
        assert np.array_equal(kept, np.arange(1, 17))
        assert rank(parts[kept + [extra]]) == 17
        assert get.entries == (3*16 + 4*trials + rejects + 1)*n
        if mode == 'poison':
            assert (trials, rejects) == ((4, 2) if single else (62, 61))
        print(' ', 'singleton' if single else 'last', len(np.unique(code)),
              spread(code, parts[kept], b, blocks), trials, rejects, get.entries // n)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print('classes: g=0 g=1 ideal-rank kept-rank min..max/union reads/n')
    print('quartets: occupied min..max/union tried rejected reads/n')
    for m in (8, 10):
        for mode in ('swaps', 'wide', 'preserve', 'random', 'reverse'):
            run(m, mode)
    run(8, 'poison')
