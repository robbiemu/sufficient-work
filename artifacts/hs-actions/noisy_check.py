"""Sparse output corruption replay. Python 3.12+, standard library, assertions on.

Run python3 -B artifacts/hs-actions/noisy_check.py from the checkout root.
Each case uses one seeded dense signed and permuted switched Walsh matrix.
The decoder sees only noisy products and exact physical rows. The indicator
method denotes a transpose product with a 0/1 vector given by its support.
The fixture and independent diagnostics are outside the decoder's counts.
All arithmetic is integral. Group and median estimates retain a factor n.
"""

from fractions import Fraction
from heapq import nlargest
from itertools import combinations, count
from math import isqrt, sumprod
from random import Random


def clip(v, b):
    return [b if a > b else -b if a < -b else a for a in v]


def moduli(n, t):
    primes = (p for p in count(32*t*t + 1)
              if all(p % d for d in range(2, isqrt(p) + 1)))
    p = next(primes)
    # Each nonzero difference below n has at most k such prime factors.
    k = 0
    while p**(k+1) < n:
        k += 1
    return [p] + [next(primes) for _ in range(2*t*k)]


def recover(x, t, oracle, audit):
    n = len(x)
    if t == 0:
        return oracle.forward(x)
    if n < 32*t*t:
        return [sumprod(oracle.row(i), x) for i in range(n)]
    primes = moduli(n, t)
    p = clip(oracle.forward(x), sum(map(abs, x)))
    while True:
        q = [a - n*b for a, b in zip(oracle.reverse(p), x)]
        u = nlargest(t+1, map(abs, q))[-1]
        if u == 0:
            return p
        q = clip(q, u)
        tables = []
        for h in primes:
            table = []
            for r in range(min(n, h)):
                group = range(r, n, h)
                w = clip(oracle.indicator(group), len(group))
                table.append(sumprod(q, w))
            tables.append(table)
        mid = len(primes)//2
        estimates = [sorted(tab[i % h] for tab, h in zip(tables, primes))[mid]
                     for i in range(n)]
        pivot = max(range(n), key=lambda i: abs(estimates[i]))
        audit(u, q, tables, estimates, pivot)
        p[pivot] = sumprod(oracle.row(pivot), x)


def fixture(n, t, transpose):
    rng = Random(7300 + t)
    rows, cols = list(range(n)), list(range(n))
    rng.shuffle(rows)
    rng.shuffle(cols)
    rs = rng.choices([-1, 1], k=n)
    cs = rng.choices([-1, 1], k=n)
    # Negate the rectangle on the low-bit subspace and its annihilator.
    def entry(i, j):
        r, c = rows[i], cols[j]
        flip = r < n//4 and c % (n//4) == 0
        return rs[i]*cs[j]*(-1)**(((r & c).bit_count() + flip) % 2)

    a = [[entry(i, j) for j in range(n)] for i in range(n)]
    if transpose:
        a = list(zip(*a))
    x = [rng.randrange(-127, 128) for _ in range(n)]
    if t == 1:
        changes = {7: n**3}  # Forces initial clipping.
    elif t == 2:
        changes = {0: 1025, 131: -1024}  # Almost cancel modulo 131.
    elif t == 3:
        changes = {0: 8192, 293: -8192, 307: 1}  # Two collisions at 0.
    else:
        # Exactly one clean residual peak of magnitude 4 survives outside
        # the ordinary magnitude-2 band because of the switched rectangle.
        assert t == 4 and not transpose
        changes = {i: rs[i]*(-1 if r == 0 else 1)
                   for i, r in enumerate(rows) if r % (n//4) == 0}
    return a, x, changes


class Trial:
    def __init__(self, a, x, changes):
        self.a, self.x, self.changes = a, x, changes
        self.n, self.t = len(x), len(changes)
        self.truth = [sum(b*c for b, c in zip(row, x)) for row in a]
        self.huge = self.n**3
        self.calls = self.groups = self.reads = self.clean_clips = 0
        self.max_input = self.max_output = self.max_dot = self.max_error = 0
        self.pivots = []

    def charge(self, bound, response):
        self.calls += 1
        self.max_input = max(self.max_input, bound)
        self.max_output = max(self.max_output, max(map(abs, response)))
        return response

    def row(self, i):
        self.reads += self.n
        return self.a[i]

    def forward(self, x):
        y = [sumprod(row, x) for row in self.a]
        assert y == self.truth
        for i, delta in self.changes.items():
            y[i] += delta
        return self.charge(max(map(abs, x)), y)

    def reverse(self, p):
        n, t = self.n, self.t
        self.e = {i: b-c for i, (b, c) in enumerate(zip(p, self.truth)) if b != c}
        assert len(self.e) == t - len(self.pivots)
        self.peak = max(map(abs, self.e.values()), default=0)
        # Independently compare the dense product with the sparse identity.
        z = [sumprod(col, p) for col in zip(*self.a)]
        exact = [sum(self.a[i][j]*v for i, v in self.e.items()) for j in range(n)]
        assert exact == [b - n*c for b, c in zip(z, self.x)]
        order = sorted(range(n), key=lambda j: -abs(exact[j]))
        leave_peak = t == 4 and not self.pivots
        bad = order[1:t+1] if leave_peak else order[:t]
        for j in bad:
            # Erase peaks or send oversized residuals with opposite signs.
            erase = self.e and (leave_peak or (t + len(self.pivots)) % 2 == 0)
            fake = 0 if erase else self.huge * (-1 if exact[j] >= 0 else 1)
            assert fake != exact[j]
            z[j] = n*self.x[j] + fake
        noisy = [b - n*c for b, c in zip(z, self.x)]
        self.u = u = sorted(map(abs, noisy), reverse=True)[t]
        assert self.peak <= 2*u <= 2*sum(map(abs, self.e.values()))
        self.q = [max(-u, min(u, b)) for b in noisy]
        self.clean_clips += sum(abs(b) > u and j not in bad for j, b in enumerate(noisy))
        self.dq = {j: b-c for j, (b, c) in enumerate(zip(self.q, exact)) if b != c}
        assert sum(map(abs, self.dq.values())) <= 2*t*sum(map(abs, self.e.values()))
        self.expected = []
        self.votes = [[] for _ in p]
        return self.charge(max(map(abs, p)), z)

    def indicator(self, group):
        n, t, size = self.n, self.t, len(group)
        assert 16*t*t*size <= n
        self.groups += 1
        w = [sum(col) for col in zip(*(self.a[i] for i in group))]
        # Maximize a signed displacement after clipping. A fixed negative
        # direction promotes the runner-up in the near-tie example.
        direction = -1 if t == 2 or self.groups % 2 else 1
        gain = [size*abs(b) - direction*b*c for b, c in zip(self.q, w)]
        bad = nlargest(t, range(n), key=gain.__getitem__)
        # Reference numerator via orthogonality and sparse corrections only.
        clean = n*sum(self.e.get(i, 0) for i in group)
        expected = clean + sum(v*w[j] for j, v in self.dq.items())
        for j in bad:
            sign = direction if self.q[j] >= 0 else -direction
            expected += self.q[j]*(sign*size - w[j])
            w[j] = sign*self.huge
        assert abs(expected - clean) <= 4*t*t*size*self.peak
        self.expected.append(expected)
        for i in group:
            self.votes[i].append(expected)
        return self.charge(1, w)

    def audit(self, u, q, tables, medians, pivot):
        assert (u, q) == (self.u, self.q)
        assert [v for table in tables for v in table] == self.expected
        self.max_dot = max(self.max_dot, max(map(abs, self.expected)))
        ref = [sorted(v)[len(v)//2] for v in self.votes]
        assert ref == medians and pivot == min(range(self.n), key=lambda i: -abs(ref[i]))
        norm = self.n*self.peak
        err = max(abs(b - self.n*self.e.get(i, 0)) for i, b in enumerate(ref))
        assert 4*err <= norm and 2*abs(self.e[pivot]) >= self.peak
        self.max_error = max(self.max_error, Fraction(err, norm))
        self.pivots.append(pivot)


def run(n, t, transpose):
    a, x, changes = fixture(n, t, transpose)
    assert all(set(row) <= {-1, 1} for row in a)
    bits = [int(''.join('1' if v == 1 else '0' for v in row), 2) for row in a]
    assert all((r ^ s).bit_count() == n//2 for r, s in combinations(bits, 2))
    case = Trial(a, x, changes)
    assert recover(x, t, case, case.audit) == case.truth
    assert case.calls == 2 + t + case.groups and case.reads == n*t
    assert case.u == 0 and set(case.pivots) == set(changes)
    if t == 2:
        assert case.pivots[0] == 131  # Absolute error 1024, strictly below 1025.
    if t == 4:
        assert case.clean_clips == 1
    print(n, t, 'AT' if transpose else 'A', case.calls, case.groups, case.reads,
          case.max_input, case.max_output, case.max_dot, case.max_error, case.pivots)


def boundary():
    # At n=2*t^2 two corruptions hide enough of W^T(e_0+e_1) to make
    # the third magnitude vanish. The small-order branch still works.
    a = [[(-1)**((i & j).bit_count() % 2) for j in range(8)] for i in range(8)]
    x = [-1] + [0]*7
    case = Trial(a, x, {0: 1, 1: 1})
    p = [0, 0] + [-1]*6
    assert p != case.truth and clip(p, sum(map(abs, x))) == p
    q = [sumprod(col, p) - 8*b for col, b in zip(zip(*a), x)]
    assert q == [2, 0]*4
    q[0] = q[2] = 0
    assert sorted(q, reverse=True)[2] == 0
    assert recover(x, 2, case, case.audit) == case.truth
    assert case.reads == 64 and case.calls == 0
    print('n=8 t=2 false zero', q, 'fallback raw_reads', case.reads)
    noiseless = Trial(a, x, {})
    assert recover(x, 0, noiseless, noiseless.audit) == case.truth
    assert noiseless.calls == 1 and noiseless.reads == 0


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print('n t side calls groups raw_reads max_input max_output max_dot median_error/M pivots')
    for config in [(128, 1, False), (256, 2, True), (512, 3, True),
                   (512, 4, False), (1024, 4, False), (2048, 1, False)]:
        run(*config)
    boundary()
