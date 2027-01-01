"""Run python3 -B artifacts/hs-pair/balanced.py (Python 3.10+).

Exact finite checks for balanced.md. The small embedding and truncation
parameters test identities only. The selection fixtures are stochastic
matrices, with no requirement that a Hadamard table realizes them.
"""

from fractions import Fraction as F
from itertools import product
from math import isqrt
from random import Random


def W(i, j):
    return (-1)**(i & j).bit_count()


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def mul(A, x):
    return [dot(row, x) for row in A]


def had(rng, n):
    rows, cols = (rng.sample(range(n), n) for _ in range(2))
    left, right = (rng.choices((-1, 1), k=n) for _ in range(2))
    return [[left[i]*right[j]*W(a, b) for j, b in enumerate(cols)]
            for i, a in enumerate(rows)]


def validate(Q):
    assert all(dot(x, y) == len(Q)*(i == j)
               for i, x in enumerate(Q) for j, y in enumerate(Q))


def dense(rng, n, q):
    """Reposition the private columns at each digit, keeping each table fixed."""
    r = n//(2*q)
    J = list(product(range(2), range(n), range(n)))
    t = len(J)
    base = [W(1, h)*W(x, j) for h, x, j in J]
    edited = [-s if x == 0 and j < r else s for s, (_, x, j) in zip(base, J)]
    assert sum(edited) == sum(base) == 0
    for word, first in [(base, 0), (edited, r)]:
        counts = [word[j:n*n:n].count(-1) for j in range(n)]
        assert counts == [int(j < first)+(n//2 if j else 0) for j in range(n)]

    keys = list(product(range(n), range(q)))
    private, order = {}, {}
    for key in keys:
        private[key] = had(rng, r)
        order[key] = rng.sample(range(2*r), 2*r)
    M = 63//r
    target = [-M] + [28]*(r-1)
    current = {key: target[:] for key in keys}
    total = {key: [0]*r for key in keys}
    steps = (2*r*M).bit_length()
    for step in range(steps):
        G, positions = {}, {}
        for key in keys:
            odd = {j for j, v in enumerate(current[key]) if v % 2}
            # Complete the odd half with public columns. pi maps slot to column.
            first = odd | set(range(r, 2*r-len(odd)))
            pi = sorted(order[key], key=lambda j: j not in first)
            positions[key] = [pi.index(j) for j in range(r)]
            rows = [row+[s*W(i, j) for j in range(r)]
                    for s in (1, -1) for i, row in enumerate(private[key])]
            G[key] = [[row[j] for j in pi] for row in rows]
        Q = [[[W(w, v)*G[a, w][ell][j] for v, j in product(range(q), range(2*r))]
              for w, ell in product(range(q), range(2*r))] for a in range(n)]
        for block in Q:
            validate(block)
        A = [[W(i, h)*W(a, x)*Q[a][c][j] for h, x, j in J] for i, a, c in J]
        if step == 0:
            for y, (i, a, c) in enumerate(J):
                for z, (l, b, e) in enumerate(J):
                    dual = [u*v for u, v in zip(A[y], A[z])]
                    assert sum(dual) == t*(y == z)
                    old, new = dot(base, dual), dot(edited, dual)
                    assert old == 2*n*(i != l)*Q[a][c][a ^ b]*Q[b][e][a ^ b]
                    assert abs(new-old) <= 4*r and bool(new) == (i != l)

        signs = rng.choices((-1, 1), k=t)
        xsum = mul(A, signs)
        ysum = mul(A, [u*v for u, v in zip(signs, edited)])
        for key in keys:
            a, w = key
            u = [0]*(2*r)
            for x, v, j in product(range(n), range(q), range(2*r)):
                slot = x*n+2*r*v+j  # h=0
                if edited[slot] < 0:
                    u[j] += W(a, x)*W(w, v)*signs[slot]
            assert [v % 2 for v in u] == [1]*r+[0]*r
            digits = [u[j] for j in positions[key]]
            assert [x % 2 for x in digits] == [x % 2 for x in current[key]]
            current[key] = [(x-y)//2 for x, y in zip(current[key], digits)]
            recovered = []
            for ell in range(2*r):
                k = a*n+w*2*r+ell
                diff = xsum[k]+xsum[n*n+k]-ysum[k]-ysum[n*n+k]
                assert diff == 4*dot(u, G[key][ell])
                recovered.append(diff)
            # Adding the top and bottom responses cancels all public columns.
            for i, v in enumerate(mul(private[key], digits)):
                raw = recovered[i]+recovered[i+r]
                assert raw == 8*v
                total[key][i] += (raw//8) << step
    for key in keys:
        decoded = [(x+r*M) % (1 << steps)-r*M for x in total[key]]
        assert decoded == mul(private[key], target)
    return t*t, len(keys)*steps


def dependence(matrix):
    """One nonzero right null vector. The matrix has more columns than rows."""
    width = len(matrix[0])
    pivots = []
    for j in range(width):
        i = len(pivots)
        k = next((k for k in range(i, len(matrix)) if matrix[k][j]), None)
        if k is None:
            continue
        matrix[i], matrix[k] = matrix[k], matrix[i]
        pivot = matrix[i][j]
        row = [x/pivot for x in matrix[i]]
        matrix[i] = row
        for k, other in enumerate(matrix):
            if k != i:
                matrix[k] = [x-other[j]*y for x, y in zip(other, row)]
        pivots.append(j)
    free = next(j for j in range(width) if j not in pivots)
    v = [F(j == free) for j in range(width)]
    for i, j in enumerate(pivots):
        v[j] = -matrix[i][free]
    return v


def compress(p, columns):
    # Work at the original mass scale, so no normalization is needed.
    mass = {}
    for i, value in enumerate(p):
        mass[i] = value
        if len(mass) <= len(columns)+1:
            continue
        rows = [[F(1)]*len(mass)] + [[c[j] for j in mass] for c in columns]
        delta = dict(zip(mass, dependence(rows)))
        step = min(mass[j]/v for j, v in delta.items() if v > 0)
        mass = {j: x-step*delta[j] for j, x in mass.items() if x != step*delta[j]}
        assert min(mass.values()) > 0
    assert sum(mass.values()) == sum(p) and len(mass) <= len(columns)+1
    assert all(sum(x*c[j] for j, x in mass.items()) == dot(p, c) for c in columns)
    return mass


def select(rng, k, n, witness=False, perturb=False):
    # Matched groups of size n give rank k. Optionally mix in a permutation.
    t = k*n
    labels = list(range(k))*n
    if not witness:
        rng.shuffle(labels)
    B = 1 << (t*t.bit_length()**6-1).bit_length()
    eta = F(1, 16*(8*t*B-1).bit_length())
    N = 8*(k+1)*t.bit_length()
    delta = eta/(16*t*(isqrt(N)+1)) if perturb else 0
    T = [[(1-delta)*F((a ^ 1) == b, n)+delta*((i ^ 1) == j)
          for j, b in enumerate(labels)] for i, a in enumerate(labels)]
    assert all(sum(row) == 1 and not row[i] for i, row in enumerate(T))
    p, q = ([F(rng.randrange(1, 100)) for _ in labels] for _ in range(2))
    if witness:
        p = [F(101 if i % 2 else 1) for i in labels]
        q = [F(2 if i % 2 else 1) for i in labels]
    avg = (sum(p)+sum(q))/t
    failures = []
    while True:
        mass = compress(p, failures)
        predictions = [q[j]+sum(x*T[i][j] for i, x in mass.items()) for j in range(t)]
        j = min(range(t), key=predictions.__getitem__)
        assert predictions[j] <= avg
        column = [row[j] for row in T]
        actual = q[j]+dot(p, column)
        if actual <= (1+eta)*avg:
            return len(failures)
        assert actual-predictions[j] > eta*sum(p)/t
        failures.append(column)
        assert len(failures) < N and (perturb or len(failures) <= k)


def sparse():
    # Two edits, k=4. Check recovery only, without assuming the load bound.
    t = 64
    base = [W(1, j)*W((j >> 1) & 1, (j >> 2) & 1) for j in range(t)]
    edited = [-s if j < 2 else s for j, s in enumerate(base)]
    assert sum(base) == sum(edited) == 0
    A = [[W(i, j) for j in range(t)] for i in range(t)]
    kept = [x if abs(x) > 8 else 0 for x in mul(A, edited)]
    assert sum(map(bool, kept)) == 4
    assert all(x*s > 0 for x, s in zip(mul(A, kept), base))
    return t


def scatter(rng):
    # S = {0}. Two extra edited slots at the same (g,j') cancel in parity.
    n, p, R, L, r = 16, 2, 2, 4, 4
    rows = list(product(range(L), range(p), range(R)))
    odd = {(0, 0, 0), (0, 1, 0), (1, 1, 1), (2, 1, 1)}
    cols = sorted(rows, key=lambda x: x not in odd)
    tables = {(w, g): had(rng, R) for w, g in product(range(L), range(p))}
    Q = [[W(w, v)*W(e, g)*tables[w, g][u][j] for v, g, j in cols] for w, e, u in rows]
    validate(Q)
    for a in range(n):
        word = rng.choices((1, -1), k=n*n)
        h = [sum(W(a, x)*word[x*n+j] for x in range(n)
                 if W(x, j)*(-1 if x == 0 and j < r else 1) < 0) for j in range(n)]
        contributions = {}
        for w, g in tables:
            incoming = [sum(W(w, v)*h[b] for b, (v, group, pos) in enumerate(cols)
                            if (group, pos) == (g, j)) for j in range(R)]
            assert [x % 2 for x in incoming] == [1, 0]
            contributions[w, g] = mul(tables[w, g], incoming)
        assert mul(Q, h) == [sum(W(e, g)*contributions[w, g][u] for g in range(p))
                             for w, e, u in rows]
    return n*len(rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rng = Random(4523871)
    checks = [dense(rng, n, q) for n, q in [(4, 2), (8, 2), (8, 4)]]
    pairs, digits = map(sum, zip(*checks))
    print("dense profile pairs", pairs, "private digit products", digits)
    failures = [select(rng, k, n) for k, n in [(2, 4), (4, 4), (8, 2)] for _ in range(64)]
    print("selections, failures, maximum", len(failures), sum(failures), max(failures))
    counts = [select(rng, 16, 2, witness=True, perturb=b) for b in (False, True)]
    assert counts == [8, 8]
    print("witness failures, exact and perturbed", counts)
    print("recovered sparse-pattern bits", sparse())
    print("scattered parity responses", scatter(rng))
