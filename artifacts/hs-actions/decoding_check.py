"""Run python3 -B artifacts/hs-actions/decoding_check.py (Python 3.12+).

Exact finite checks for the packed step in correction.md and the conflict
graph in decoding.md. Count product calls by the decoder. The dense oracle,
fixtures and audits are separate. Graph inputs are proposed lines, skipping
field interpolation, rectangle completion and transcript validation.
"""

from itertools import combinations, count
from math import isqrt, sumprod


def walsh(n):
    return [[1 - 2*((i & j).bit_count() % 2) for j in range(n)] for i in range(n)]


def groups(n, u, v):
    primes = (p for p in count(32*u*v+1)
              if all(p % d for d in range(2, isqrt(p)+1)))
    first = next(primes)
    k = 0
    while first**(k+1) < n:
        k += 1
    for p in [first] + [next(primes) for _ in range(2*u*k)]:
        for r in range(min(n, p)):
            yield range(r, n, p)


def clip(x, b):
    return max(-b, min(x, b))


def recover(x, u, v, forward, transpose, audit):
    n, B = len(x), max(1, *map(abs, x))
    assert 4*u*v < n
    p = [clip(y, n*B) for y in forward(x)]
    C = 2*n*B
    g_max = max(1, n//(8*u*v))
    while C:
        # Retain a factor n on delta, group sums and medians.
        delta = 2*u*v*C*g_max
        votes = [[] for _ in x]
        estimates = []
        for group in groups(n, u, v):
            g = len(group)
            assert g <= g_max
            base = 2*g+1
            query = [base*y for y in p]
            for i in group:
                query[i] += 1
            total = 0
            for y, z in zip(transpose(query), x, strict=True):
                a, r = divmod(clip(y, base*n*n*B+g)+g, base)
                total += clip((a-n*z)*(r-g), u*C*g)
            estimates.append((group, total))
            for i in group:
                votes[i].append(total)
        med = [sorted(row)[len(row)//2] for row in votes]
        step = [(1 if m > 0 else -1)*max(0, (abs(m)-delta+n-1)//n) for m in med]
        updated = [a-b for a, b in zip(p, step)]
        audit(p, C, estimates, med, delta, updated)
        p, C = updated, 2*delta//n
    return p


def packed(n, u, v):
    sharp = n == 32
    A = walsh(n)
    if not sharp:
        # Change both physical labelings. Rows 0 and 67 collide modulo 67.
        A = [[A[(3*i+5) % n][(5*j+7) % n] for j in range(n)] for i in range(n)]
    x = [-1]*n if sharp else [j % 17 - 8 for j in range(n)]
    truth = [sumprod(row, x) for row in A]
    calls = [0, 0]
    errors = []

    def forward(z):
        calls[0] += 1
        y = [sumprod(row, z) for row in A]
        if sharp:
            y[0] = 32
        else:
            y[0] += 100
            y[67] -= 100
        return y

    def transpose(z):
        calls[1] += 1
        y = [sumprod(col, z) for col in zip(*A)]
        for k in range(v):
            j = (calls[1]+k) % n
            if sharp and z[0] % 3 == 1:
                assert y[j] == z[0]
                y[j] -= 2  # Reverse the indicator sign on these same v slots.
            else:
                y[j] = (-1)**j * n**6
        return y

    def audit(p, C, estimates, med, delta, updated):
        e = [a-b for a, b in zip(p, truth)]
        errors.append(max(map(abs, e)))
        assert errors[-1] <= C and sum(bool(t) for t in e) <= u
        for group, total in estimates:
            assert abs(total-n*sum(e[i] for i in group)) <= 2*u*v*C*len(group)
        for i, t in enumerate(e):
            assert abs(med[i]-n*t) <= delta
            left = updated[i]-truth[i]
            assert t*left >= 0 and abs(left) <= min(abs(t), 2*delta//n)
        if sharp:
            assert e[0] == C and med[0] == n*C-delta
            assert updated[0]-truth[0] == 7*C//8
        elif len(errors) == 1:
            assert list(estimates[0][0]) == [0, 67] and e[0] == -e[67] == 100

    assert recover(x, u, v, forward, transpose, audit) == truth
    assert calls == [1, len(errors)*(32 if sharp else 67+71+73+79+83)]
    print('packed', n, u, v, 'forward,transpose', *calls, 'raw reads 0',
          'initial to final peak', errors + [0])


def cover(F, G, u, v, first):
    """Vertex labels are row i and column n+j. G lists columns."""
    n = len(F)
    lines = F+G
    edges = set()
    for a, b in combinations(range(2*n), 2):
        if a < n <= b:
            conflict = F[a][b-n] != G[b-n][a]
        else:
            conflict = sumprod(lines[a], lines[b]) != 0
        if conflict:
            edges.add((a, b))
    assert set(first) <= edges
    left = [v]*n + [u]*n
    neighbors = [set() for _ in lines]
    for a, b in first + sorted(edges-set(first)):
        neighbors[a].add(b)
        neighbors[b].add(a)
        charge = min(left[a], left[b])
        left[a] -= charge
        left[b] -= charge
    saturated = {i for i, c in enumerate(left) if c == 0}
    assert all(a in saturated or b in saturated for a, b in edges)
    return edges, saturated, [s-saturated for s in neighbors]


def graph(n, height, u, v):
    assert 4*u*v >= n and all(n//a > 2*v for a in range(1, 2*u+1) if n % a == 0)
    A = walsh(n)
    switched = [row[:] for row in A]
    for i in range(height):
        for j in range(0, n, height):
            switched[i][j] *= -1
    assert all(sumprod(r, s) == 0 for r, s in combinations(switched, 2))
    F = switched[:u] + A[u:]
    G = [list(col) for col in zip(*A)]
    for j in range(0, v*height, height):
        G[j] = [row[j] for row in switched]
    # Fix a legal edge order before running the graph algorithm.
    first = []
    if u == v:
        first = [(0, 7)] + [(i, n+8*(6+i)) for i in range(1, 5)]
        first += [(n+8*i, n+8*(11+i)) for i in range(5)]
    edges, sat, guesses = cover(F, G, u, v, first)
    rows, cols = set(range(n)), set(range(n, 2*n))
    bad = {i for i in rows if F[i] != A[i]}
    bad |= {n+j for j, col in enumerate(zip(*A)) if G[j] != list(col)}
    good = (set(range(height)) | set(range(n, 2*n, height))) - bad
    assert edges == {tuple(sorted((a, b))) for a in bad for b in good}
    enlarged = bad | sat
    r, c = len(rows & enlarged), len(cols & enlarged)
    assert v*r+u*c <= 4*u*v and r*c <= 4*u*v < 2*n
    for axis in (rows, cols):
        missing = (bad-sat) & axis
        assert not missing or any(guesses[i] & axis == missing for i in good)
    remaining = sorted((bad-sat) & rows), sorted(i-n for i in (bad-sat) & cols)
    if u == v:
        assert remaining == ([5, 6], [40, 48])
    else:
        # Unit capacities would saturate both sides of this K18,18.
        assert remaining == ([], list(range(28, 60, 4)))
    print('graph', n, u, v, 'edges', len(edges), 'saturated', len(sat),
          'unsaturated bad rows,cols', *remaining)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    packed(32, 1, 7)
    packed(128, 2, 1)
    graph(128, 8, 7, 7)
    graph(128, 4, 3, 15)
