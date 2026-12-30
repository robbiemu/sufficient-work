"""Run python3 -B artifacts/hs-actions/repair_check.py (Python 3.12+).

Finite repair.md replay. Charge one CRT setup, one root decode per batch,
predictor applications and the union of scalar probes. Counts exclude
fixture construction, independent dense checks and tests of the patch.
No timings or total operation counts. Short modular inverses use Python pow.
"""

from collections import Counter
from fractions import Fraction
from itertools import accumulate, combinations, product
from math import sumprod


def residue(x, q):
    # Large registers need only comparisons, addition and subtraction.
    r, d = abs(x), q
    stack = []
    while d <= r:
        stack.append(d)
        d += d
    for d in reversed(stack):
        if d <= r:
            r -= d
    return q-r if x < 0 and r else r


def crt(n):
    """Pad all batches to the same dyadic width. Bound row masses by n^5."""
    limit = 2
    while True:
        sieved = [False]*(limit+1)
        primes = []
        for p in range(2, limit+1):
            if not sieved[p]:
                primes.append(p)
                for i in range(p*p, limit+1, p):
                    sieved[i] = True
        if len(primes) >= n:
            break
        limit *= 2
    moduli = primes[:n]
    for i, p in enumerate(moduli):
        while moduli[i] <= 2*n**5:
            moduli[i] *= p
    layers = [moduli]
    while len(layers[-1]) > 1:
        layer = layers[-1]
        layers.append([a*b for a, b in zip(layer[::2], layer[1::2], strict=True)])
    root = layers.pop()[0]
    # Downward pass with both the complementary product and its residue.
    pairs = [(1, 1)]
    for layer in reversed(layers):
        children = []
        for i, q in enumerate(layer):
            c, w = pairs[i//2]
            other = layer[i^1]
            children.append((c*other, residue(w*other, q)))
        pairs = children
    basis = [c*pow(w, -1, q) for (c, w), q in zip(pairs, moduli)]

    def decode(value):
        parts = [residue(value, root)]
        for layer in reversed(layers):
            parts = [residue(parts[i//2], q) for i, q in enumerate(layer)]
        return [r if 2*r <= q else r-q for r, q in zip(parts, moduli)]

    return basis, decode


def repair(n, eta, apply, read_batch, audit):
    basis, decode = crt(n)

    def transpose(kind, c):
        if kind == 'B':
            return apply(c, True)
        if kind == 'Z':
            return apply(transpose('L', c), True)
        y = apply(apply(c, kind == 'L'), kind == 'R')
        return [a-n*b for a, b in zip(y, c)]

    def query(kind, requests):
        values = []
        for start in range(0, len(requests), n):
            batch = requests[start:start+n]
            c, diff = [0]*n, [0]*(n+1)
            for (i, lo, hi), code in zip(batch, basis):
                c[i] += code
                diff[lo] += code
                diff[hi] -= code
            w = transpose(kind, c)
            h = list(accumulate(diff))[:-1]
            value = sumprod(h, w if kind == 'B' else [a*a for a in w])
            answers = decode(value)[:len(batch)]
            audit(kind, batch, answers)
            values.extend(answers)
        return values

    full = [(i, 0, n) for i in range(n)]
    u, v = [[a/(4*eta**2*n) for a in query(kind, full)] for kind in ('L', 'R')]
    order = sorted(range(n), key=v.__getitem__, reverse=True)
    lines = set()
    for i, a in enumerate(u):
        for j in order:
            if a*v[j] < eta*n/4:
                break
            lines.add((i, j))

    cubic = set()
    level = full
    while level:
        children = []
        for (i, lo, hi), mass in zip(level, query('Z', level), strict=True):
            if mass < (eta*n)**2:
                continue
            if hi-lo == 1:
                cubic.add((i, lo))
            else:
                mid = (lo+hi)//2
                children.extend([(i, lo, mid), (i, mid, hi)])
        level = children

    sites = sorted(lines | cubic)
    predicted = query('B', [(i, j, j+1) for i, j in sites])
    observed = read_batch(sites)
    patch = {s: a-b for s, a, b in zip(sites, observed, predicted, strict=True) if a != b}
    return patch, lines, cubic


def sparse(base, delta):
    def apply(x, transposed):
        y = base(x, transposed)
        for (i, j), d in delta.items():
            if transposed:
                y[j] += d*x[i]
            else:
                y[i] += d*x[j]
        return y
    return apply


def gram(A):
    return [[sumprod(a, b)-len(A)*(i == j) for j, b in enumerate(A)]
            for i, a in enumerate(A)]


def run(name, n, changed, relabel=False):
    ids = range(n)
    rows = [(3*i+1) % n for i in ids] if relabel else ids
    cols = [(5*j+3) % n for j in ids] if relabel else ids
    A = [[1-2*((i & j).bit_count() % 2) for j in cols] for i in rows]
    B = [row[:] for row in A]
    for i, j in changed:
        B[i][j] *= -1
    assert not any(map(any, gram(A)))
    L, R = gram(B), gram(list(zip(*B)))
    Z = [[sumprod(row, col) for col in zip(*B)] for row in L]
    dense = dict(B=B, L=L, R=R, Z=Z)
    m = len(changed)
    if m == n:
        assert all(not any(map(any, d)) for d in (L, R, Z)) and B != A
        print(name, n, 'excluded m=n, all three matrices vanish')
        return
    eta = Fraction(n-m, n)
    counts = Counter()

    def walsh(x, transposed):
        src, dst = (rows, cols) if transposed else (cols, rows)
        y = [0]*n
        for j, k in enumerate(src):
            y[k] = x[j]
        d = 1
        while d < n:
            for i in range(0, n, 2*d):
                for k in range(i, i+d):
                    y[k], y[k+d] = y[k]+y[k+d], y[k]-y[k+d]
            d *= 2
        return [y[i] for i in dst]

    predictor = sparse(walsh, {(i, j): 2*B[i][j] for i, j in changed})

    def apply(x, transposed):
        counts['BT' if transposed else 'B'] += 1
        return predictor(x, transposed)

    def read(sites):
        assert 'reads' not in counts
        counts['reads'] = len(sites)
        return [A[i][j] for i, j in sites]

    def audit(kind, batch, answers):
        counts['requests'] += len(batch)
        counts[kind+' batches'] += 1
        for (i, lo, hi), answer in zip(batch, answers, strict=True):
            row = dense[kind][i][lo:hi]
            assert answer == (row[0] if kind == 'B' else sum(a*a for a in row))

    patch, lines, cubic = repair(n, eta, apply, read, audit)
    assert patch == {(i, j): 2*A[i][j] for i, j in changed}
    assert counts['reads'] == len(lines | cubic)
    assert counts['B'] == 2+counts['Z batches']
    assert counts['BT'] == 2+2*counts['Z batches']+counts['B batches']
    assert cubic == {(i, j) for i in ids for j in ids if abs(Z[i][j]) >= n-m}
    lr = [[sumprod(r, r) for r in D] for D in (L, R)]
    assert lines == {(i, j) for i in ids for j in ids
                     if lr[0][i]*lr[1][j]*n*n >= 4*(n-m)**5}
    if name == 'corner':
        assert Z[0][0] == 0 and (0, 0) in lines-cubic
        assert len(lines) == 64 and len(cubic) == 34  # Includes equality on both tests.
    if name == 'one':
        assert (0, 0) in cubic-lines
        assert all(Fraction(s[0], 4*eta**2*n) == Fraction(64, 63) for s in lr)
    if name == 'joint':
        assert Z[0][0] == -22 and changed-cubic == {(0, 0)}
        assert Z[31][31] == 62 and changed-lines == {(31, 31)}
        assert len(lines) == 29 and len(cubic) == 8 and counts['reads'] == 30
    exact = sparse(predictor, patch)
    for j in ids:
        unit = [int(k == j) for k in ids]
        assert exact(unit, False) == [row[j] for row in A]
        assert exact(unit, True) == A[j]
    batches = sum(counts[k+' batches'] for k in dense)
    if name:
        print(name, n, m, len(lines), len(cubic), counts['reads'], counts['requests'],
              batches, counts['B'], counts['BT'])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print('case n m line cubic raw_reads requests batches B BT')
    run('clean', 8, set())
    run('corner', 8, {(0, 0), (0, 1), (0, 2), (4, 0)})
    run('one', 64, {(0, 0)})
    run('joint', 32, {(0, 4*j) for j in range(7)} | {(1, 0), (31, 31)})
    run('cross', 64, {(7, j) for j in range(19)} | {(i, 5) for i in range(14)}, True)
    run('row', 8, {(0, j) for j in range(8)})
    run('switch', 64, {(i, j) for i in range(8) for j in range(0, 64, 8)})
    cases = 0
    for m in range(4):
        for sites in combinations(product(range(4), repeat=2), m):
            run(None, 4, set(sites), True)
            cases += 1
    assert cases == 697
    print('order 4, all error sets with m < 4', cases)
