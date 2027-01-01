"""Finite online quadratic trials. Python 3.12, NumPy 2, assertions enabled.

A product uses the raw matrix on integer numerators. Walsh inputs x and
responses Hx have denominators sqrt(n) and n respectively. Scores, peaks
and energies are for the tested orientation. Dense setup, group counts
and the all-row kernel estimate are diagnostics outside the learner.
Each run charges its own products and n scalar reads per failed row.
The observed-label runs share one panel per orientation and layout.
"""
from fractions import Fraction
from itertools import combinations

import numpy as np


def parity(x):
    return x.bit_count() & 1


def sign(x):
    return 1 - 2 * (np.bitwise_count(x) & 1).astype(np.int64)


def walsh(a):
    out = a.copy()
    d = 1
    while d < len(out):
        b = out.reshape(-1, 2*d)
        left, right = b[:, :d], b[:, d:]
        left[:], right[:] = left+right, left-right
        d *= 2
    return out


def echelon(words):
    """Binary row elimination with highest-bit pivots."""
    pivots = {}
    for x in words:
        while x:
            i = x.bit_length() - 1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return pivots


def nullspace(pivots, size):
    basis = []
    for j in range(size):
        if j not in pivots:
            v = 1 << j
            for i in sorted(pivots):
                v |= parity(v & pivots[i]) << i
            basis.append(v)
    return basis


def monomials(k):
    pairs = list(combinations([1 << i for i in range(k)], 2))
    return [sum(1 << j for j, (u, v) in enumerate(pairs) if u & x and v & x)
            for x in range(1 << k)]


def polar(q, x, y):
    return q[x] ^ q[y] ^ q[x ^ y]


def conditions(q, row, mode, V):
    """Eliminate the row's auxiliary affine coefficients, or enforce isotropy."""
    support = np.flatnonzero(walsh(row)).tolist()
    if mode == 'affine':
        assert not V
        # Low bits represent the quadratic coefficients. Highest pivots
        # eliminate the affine terms (including the constant) first.
        limit = q[-1] + 1
        eqs = echelon((len(q) + x) * limit + q[x] for x in support)
        return [w for w in eqs.values() if w < limit]
    assert mode == 'iso'
    span = echelon(V + [x ^ support[0] for x in support])
    return [polar(q, x, y) for x, y in combinations(span.values(), 2)]


def choose(q, constraints):
    """Fix free coefficients in order, minimizing conditional expected |ker J|."""
    basis = nullspace(constraints, q[-1].bit_length())
    units = [1 << i for i in range(len(q).bit_length()-1)]
    groups = [[] for _ in basis]
    weights = []
    for v in range(len(q)):
        # Equations on coefficients of J in basis, one for each bit of Jv.
        masks = [polar(q, v, u) for u in units]
        rows = echelon(sum(parity(a & b) << j for j, b in enumerate(basis))
                       for a in masks)
        # Probabilities in units 1/n. At pivot j the equation either
        # becomes impossible or doubles the surviving probability.
        weights.append(len(q) >> len(rows))
        for j, row in rows.items():
            groups[j].append((v, row))
    expected = Fraction(sum(weights), len(q))
    prefix = form = 0
    for j, group in enumerate(groups):
        need = [(v, parity(prefix & row)) for v, row in group]
        diff = sum(weights[v] if bit else -weights[v] for v, bit in need)
        take = int(diff < 0)
        prefix |= take << j
        if take:
            form ^= basis[j]
        for v, bit in need:
            weights[v] = 2*weights[v] if bit == take else 0
    assert all(parity(form & w) == 0 for w in constraints.values())
    K = {v for v in range(len(q)) if all(not parity(form & polar(q, v, u)) for u in units)}
    assert weights == [len(q) if v in K else 0 for v in range(len(q))]
    assert len(K) <= expected
    return expected, form, K


def fixture(seed):
    """Two Walsh layers with four swaps per axis, hidden by physical order."""
    ids = np.arange(256)
    rng = np.random.default_rng(seed)
    a, u = divmod(rng.permutation(ids), 16)
    b, v = divmod(rng.permutation(ids), 16)

    def swap(t, x):
        return np.where(np.isin(t, [1, 2, 4, 8]) & ((x == 0) | (x == t)), x ^ t, x)

    def f(x):
        return sign(x & (x >> 2))

    left = sign(u[:, None] & swap(a[:, None], b))
    right = sign(v & swap(b, a[:, None]))
    D = np.where(f(a[:, None]) == 1, 1, f(b))
    A = f(u[:, None]) * left * D * right * f(v)
    assert np.array_equal(A @ A.T, 256*np.eye(256, dtype=np.int64))
    return [(A, 16*b + v, f(v)), (A.T, 16*a + u, f(u))]


def periods(A):
    bits = (A * A[0] * A[:, :1] * A[0, 0]) < 0
    rows = {int.from_bytes(row.tobytes()) for row in np.packbits(bits, axis=1)}
    return sum(all((r ^ t) in rows for r in rows) for t in rows)


def learn(A):
    """One all-ones product and 1+3k full lines on these fixtures."""
    n = len(A)
    response = A @ np.ones(n, dtype=np.int64)
    subset = np.flatnonzero(response**2 == n)
    base = A[subset[0]]
    code = np.zeros(n, dtype=np.int64)
    selected = []
    for j in range(n.bit_length()-1):
        p, r = np.flatnonzero(code == 0)[:2]
        split = A[:, p]*base[p] != A[:, r]*base[r]
        i = subset[split[subset]][0]
        selected.append(int(i))
        code |= ((A[i]*base < 0).astype(np.int64) << j)
    assert len(np.unique(code)) == n
    assert max(response**2) == 16*n and len(subset) == 96
    print('seed peak 4, unit rows', len(subset),
          'anchor', subset[0], 'panel', selected, 'reads/n', 1+3*len(selected))
    return code, base


def trial(product, q, form, K, V, half):
    """Return a failed row with its reason, or the accepted move and shift."""
    n = len(q)
    ids = np.arange(n)
    s = np.array([1 - 2*parity(form & w) for w in q])
    x = walsh(s)
    C = np.flatnonzero(x)
    assert np.all(x[C]**2 == n*len(K)) and len(C)*len(K) == n
    y = product(x)
    if max(abs(y)) > n:
        i = abs(y).argmax()
        return i, f'peak={Fraction(int(abs(y[i])), n)}'
    assert np.all(abs(y) == n)
    if not V:
        return None, (x, y, 0)
    # I consists of labels with the bottom len(V) bits zero.
    mask = sum(V)
    z = np.zeros(n, dtype=np.int64)
    for e in V:
        test = product(x * sign(ids & e))
        if max(abs(test)) > n:
            i = abs(test).argmax()
            return i, f'probe={Fraction(int(abs(test[i])), n)}'
        assert np.all(abs(test) == n)
        z |= e * (test != y)
    bad = ~np.isin(z, C & mask)
    if bad.any():
        return bad.argmax(), 'incompatible'

    # x^2/n = M on C. For I a subspace, only the low shift bits matter.
    mass = len(K) * np.bincount(C & mask, minlength=mask+1)
    shifts = C ^ C[0] ^ mass.argmax()
    low = shifts & mask
    assert mass.max() >= n//(1+mask) and np.all(mass[low] == mass.max())
    hits = np.bincount(low, minlength=mask+1)[z]
    assert np.all(n*hits == len(shifts)*mass.max())
    scores = np.bincount(z.reshape(2, -1)[half], minlength=mask+1)[low]
    j = scores.argmin()
    t = shifts[j]
    live = x[ids ^ t] * ((ids & mask) == 0)
    actual = product(live)
    assert (live @ live) == n*mass.max() and (actual @ actual) == n*n*mass.max()
    predicted = z == low[j]
    bad = actual**2 != n*n*predicted
    if bad.any():
        i = bad.argmax()
        peak = Fraction(int(max(abs(actual))), n)
        score = Fraction(int((actual**2).reshape(2, -1)[half].sum()), n*n)
        # A bad prediction still gives a measured candidate. Record how
        # much energy scaling into both boxes would retain if it scores.
        keep = mass.max().item() / max(Fraction(len(K)), peak**2)
        fallback = keep if 2*score <= mass.max() else 'miss'
        return i, (f'shift={t} square={int(predicted[i])}->{Fraction(int(actual[i]**2), n*n)}'
                   f' score={scores[j]}->{score} peak={peak} fallback={fallback}')
    assert 2*scores[j] <= mass.max()
    return None, (live, actual, t)


def run(A, code, base, mode, width, half):
    """Use given labels and base. Charge each failing row as n reads."""
    n = len(A)
    k = n.bit_length()-1
    q = monomials(k)
    V = [1 << j for j in range(width)]
    products = 0

    def product(x):
        nonlocal products
        products += 1
        assert max(abs(x)) <= n
        return A @ (base*x[code])

    def row_conditions(i):
        row = np.empty(n, dtype=np.int64)
        row[code] = A[i]*base
        return conditions(q, row, mode, V)

    cuts = {}
    previous = 0
    trace = []
    while True:
        E, form, K = choose(q, cuts)
        M = len(K)
        dim = k*(k-1)//2 - len(cuts)
        assert previous <= E
        previous = E
        state = f'({dim},{E},{M})'
        i, result = trial(product, q, form, K, V, half)
        if i is None:
            break
        new = echelon([*cuts.values(), *row_conditions(i)])
        drop = len(new) - len(cuts)
        assert drop > 0 and any(parity(form & w) for w in new.values())
        trace.append(f'{state} row{i}:{result} -{drop}')
        cuts = new

    x, y, shift = result
    assert max(x**2) == n*M and max(y**2) == n*n
    scores = [Fraction(int(ys @ ys), n*n*M) for ys in np.split(y, 2)]
    energy = Fraction(int(x @ x), n*M)
    assert sum(scores) == energy and 2*scores[half] <= energy and energy > 0
    # Separate dense diagnostic. The learner has already returned.
    star = echelon(w for i in range(n) for w in row_conditions(i))
    bound = choose(q, star)[0]
    assert E <= bound
    print(mode, width, half, *trace, state, 'E*', bound, 'products', products,
          'reads/n', len(trace), 'shift', shift, 'peaks^2', 1, Fraction(1, M),
          'energy', energy, 'halves', *scores)
    return energy, scores, len(trace)


def replay(seed):
    for name, (A, supplied, signs) in zip(('A', 'AT'), fixture(seed)):
        assert periods(A) == 1
        print(seed, name, 'supplied')
        for mode in ('affine', 'iso'):
            energy, _, _ = run(A, supplied, signs, mode, 0, 0)
            assert energy == (16 if mode == 'affine' else 1)
        print(seed, name, 'observed')
        code, base = learn(A)
        for mode in ('affine', 'iso'):
            run(A, code, base, mode, 0, 0)
        first, second = [run(A, code, base, 'iso', 1, h) for h in (0, 1)]
        if seed == 2 and name == 'A':
            assert first == (32, [Fraction(27, 2), Fraction(37, 2)], 1)
            assert second == (32, first[1][::-1], 2)
        if seed == 33 and name == 'AT':
            assert first == (128, [61, 67], 0)
            assert second == (1, [Fraction(1, 2)]*2, 1)
            for half in (0, 1):
                run(A, code, base, 'iso', 2, half)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print('mode width half, (dimension,E,M), unscaled failures, scaled peaks and energies')
    # Selected from layouts 0..39 to exercise shift failures and severe cuts.
    for seed in (2, 33):
        replay(seed)
