"""Run python3 -B artifacts/hs-actions/regrouping_check.py (Python 3.10+).

Exact small examples for regrouping.md. The two probe schedules are fixtures.
They test the simulation, not a compressor, asymptotic bound or HS algorithm.
"""

from collections import Counter, defaultdict
from itertools import combinations, product


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def walsh(i, j):
    return (-1)**((i & j).bit_count() % 2)


def spread():
    W = [[walsh(i, j) for j in range(4)] for i in range(4)]
    mod = [row[:3] + [-row[3]] for row in W]
    # 4Q = W diag(sigma) W^T, the certificate for all real v.
    Q4 = [[dot(a, b) for a in W] for b in mod]
    assert all(abs(x) == 2 for row in Q4 for x in row)
    assert all(dot(a, b) == 16*(i == j)
               for i, a in enumerate(Q4) for j, b in enumerate(Q4))
    assert list(map(sum, W)) == [4, 0, 0, 0]
    assert list(map(sum, mod)) == [2, 2, 2, -2]
    for v in product(range(-2, 3), repeat=4):
        a, b = (sum(abs(dot(row, v)) for row in M) for M in (W, mod))
        assert (a+b)**2 >= 32*dot(v, v)
        if v[1] == v[3] == 0:  # E = {0, 2}
            assert a == b and a*a >= 8*dot(v, v)
        if v == (1, 0, 1, 0):
            assert a == b == 4
    print('s=4 kappa^2=1/2 attained for the two-word average and the half')


def layout(factors):
    """For s=t=B=2 return (batch, original table, original column) at r,x."""
    active = [{j for j in range(2) if len({A[j::2] for A in choices}) > 1}
              for choices in factors]
    order = sorted(range(4), key=lambda k: -len(active[k]))
    heights = [len(active[k]) for k in order[::2]]
    H, V = sum(heights), sum(map(len, active))
    assert 0 <= 2*H-V <= 4
    layers = []
    for r in range(2):
        inside, outside = [], []
        for b, k in enumerate(order[r::2]):
            cols = sorted(range(2), key=lambda j: j not in active[k])
            for p, j in enumerate(cols):
                (inside if p < heights[b] else outside).append((b, k, j))
        # Rotate X in layer one. All active columns must still land in X.
        layer = inside[r:] + inside[:r] + outside
        assert len(layer) == len(set(layer)) == 4
        assert all(j not in active[k] for _, k, j in layer[H:])
        layers.append(layer)
    return layers, H, V


def transcripts(worlds, factors, first):
    phi, H, V = layout(factors)
    assert (H, V) == ((4, 8) if first else (3, 5))
    groups = defaultdict(set)
    for world in worlds:
        M = [[walsh(r, ell)*walsh(a, b)*world[k][2*y+j]
              for b, k, j in phi[r] for ell in range(2)]
             for r, a, y in product(range(2), repeat=3)]
        assert all(dot(u, v) == 0 for u, v in combinations(M, 2))
        # Fix a=ell=1. Each query gives (r,y,x). In pass one learn an
        # L-shape in table 0 and one column in table 2 or 3 by the first sign.
        if first:
            r, x = (0, 2) if M[2][1] > 0 else (1, 1)
            probes = [(0, 0, 0), (0, 1, 0), (0, 0, 1), (r, 0, x), (r, 1, x)]
        else:
            # Revisit the forced fourth entry, finish the partially known
            # table and determine one column in another table.
            probes = [(1, 1, 3), (0, 0, 2), (0, 0, 0), (0, 1, 0)]
        tape = tuple((r, y, x, M[4*r+2+y][2*x+1]) for r, y, x in probes)
        groups[tape].add(world)

    # Compare joint filtering on physical entries to private one-sign reads.
    for tape, joint in groups.items():
        remaining = list(factors)
        for r, y, x, sign in tape:
            b, k, j = phi[r][x]
            value = (-1)**(r+b)*sign
            remaining[k] = {A for A in remaining[k] if A[2*y+j] == value}
        assert joint == set(product(*remaining))
        yield joint, remaining


def passes():
    h = [4, 3, 2, 2, 1, 0, 0, 0]  # Separate s=4 example in (3).
    H, V = sum(h[::4]), sum(h)
    assert (H, V, 4*H-V) == (5, 12, 8)

    tables = [A for A in product((-1, 1), repeat=4) if dot(A[:2], A[2:]) == 0]
    assert len(tables) == 8
    factors = [tables]*4
    counts = Counter()
    for joint, remaining in transcripts(product(*factors), factors, True):
        counts[1, len(joint)] += 1
        for final, choices in transcripts(joint, remaining, False):
            counts[2, len(final)] += 1
            assert sum(len(c) == 1 for c in choices) == 2
    assert counts == {(1, 128): 32, (2, 16): 256}
    print('s=t=B=2 transcripts x survivors 32 x 128 -> 256 x 16')


def collisions():
    # s=16,t=2,B=8,L=4. Each nonzero xor mask pairs the 16 positions.
    def matching(m):
        return [(x, x^m) for x in range(16) if x < (x^m)]

    layers = [matching(m) for m in [*range(1, 16), 1]]
    edges = Counter(pair for layer in layers for pair in layer)
    for n in range(1, 5):
        for U in combinations(range(16), n):
            assert sum(edges[p] for p in combinations(U, 2)) <= 6*n
            # Example weights x+1 on U, zero elsewhere, in (5).
            loss = sum((x+1)*edges[x, y] for x, y in combinations(U, 2))
            assert loss <= 6*sum(x+1 for x in U)

    # The first row of each Walsh-2 table can flip with the second fixed.
    # At a=ell=0 take T to subtract x=1 from x=0. Flip just the table
    # containing 0. The change cancels exactly when 1 belongs to it too.
    def hidden(layer):
        row = [1]*16
        for i, j in layer:
            if 0 in (i, j):
                row[i] = row[j] = -1
        return row[0] - row[1] == 0

    repeated = [matching(1)]*16
    assert sum(map(hidden, layers)) == edges[0, 1] == 2
    hits = sum((0, 1) in layer for layer in repeated)
    assert sum(map(hidden, repeated)) == hits == 16 > 6*2  # (4) fails for U={0,1}.
    print('layers hiding a row flip 2/16 dispersed, 16/16 repeated')


def energy():
    # d=8, |S|=4. Omit the four zero columns and check every raw sign row.
    def audit(T):
        mass = [dot(col, col) for col in zip(*T, strict=True)]
        peak = max(sum(dot(e, v)**2 for e in T) for v in product((-1, 1), repeat=4))
        return sum(mass), sum(min(1, x) for x in mass), peak

    assert audit([(1, 1, 0, 0), (0, 0, 1, -1)]) == (4, 4, 8)
    assert audit([(2, 0, 0, 0)]) == (4, 1, 4)
    assert audit([(1, 0, 0, 0)]*4) == (4, 1, 4)
    print('energy 4, capped mass 4 disjoint, 1 concentrated, 1 repeated')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    spread()
    passes()
    collisions()
    energy()
