"""python3 -B artifacts/hs-flags/hidden_check.py

Finite replay of hidden.md. Negative signs are bits set in packed columns.
The learner gets only scalar bits. It materializes its own predictions and
uses all addresses of Hamming weight at most the rank bound (solve on pivot
columns). The checks concern the fixtures below. They do not test the rank
disperser, circuit costs, all aborts on invalid inputs or asymptotic bounds.
"""

from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt
from random import Random


def bit(x, i):
    return x >> i & 1


def dot(x, y):
    return (x & y).bit_count() % 2


def pack(bits):
    return sum(v << i for i, v in enumerate(bits))


def units(b):
    return [1 << i for i in range(b.bit_length()-1)]


def independent(values):
    """Indices of independent vectors in input order."""
    pivots = {}
    for i, v in enumerate(values):
        while v:
            d = v.bit_length()
            if d not in pivots:
                pivots[d] = v
                yield i
                break
            v ^= pivots[d]


def extend(origin, directions):
    out = [origin]
    for v in directions:
        out += [x ^ v for x in out]
    return out


def hull(points):
    """Affine coordinates on the hull, with basis points from the input."""
    if not points:
        return []
    a = sorted(points)
    return extend(a[0], (a[i] ^ a[0] for i in independent(x ^ a[0] for x in a)))


def walsh(values):
    w = list(values)
    for d in units(len(w)):
        for i in range(len(w)):
            if not i & d:
                w[i], w[i+d] = w[i]+w[i+d], w[i]-w[i+d]
    return w


def projected(labels, width, limit):
    """List projected flats by prefix. All masses are scaled by b."""
    b = len(labels)
    flats = [[0]]
    for i in range(width):
        step = 1 << i
        count = Counter(z % (2*step) for z in labels)
        old, flats = flats, []
        for U in old:
            a = b // len(U)
            free = U + [z+step for z in U]
            if a > 1 and sum(min(a//2, count[z]) for z in free) >= b-limit:
                flats.append(free)
            lo = [min(a, count[z]) for z in U]
            hi = [min(a, count[z+step]) for z in U]
            total = sum(lo)+sum(hi)
            for x, w in enumerate(walsh(u-v for u, v in zip(lo, hi))):
                for c in (0, 1):
                    if total + (-1)**c*w >= 2*(b-limit):
                        flats.append([z + step*(c ^ dot(x, t)) for t, z in enumerate(U)])
        assert max(Counter(map(len, flats)).values(), default=0) <= 4
    return [U for U in flats if len(U) == b]


def recover(reads, labels, width, divisor):
    """labels maps observed projections to physical columns."""
    b = len(labels)
    limit = b // divisor
    domain = set(range(b))
    for U in projected(labels, width, limit):
        obs = {y: labels[z] for y, z in enumerate(U) if z in labels}
        todo = [set(hull(domain - obs.keys()))]
        while todo:
            R = todo.pop()
            if len(R) > limit:
                continue
            order = hull(domain - R)
            origin = reads.col(obs[order[0]])
            fit = extend(origin, (origin ^ reads.col(obs[order[u]]) for u in units(b)))
            F = dict(zip(order, fit))
            for y in range(b):
                if y not in R and y.bit_count() <= 2:
                    error = F[y] ^ reads.col(obs[y])
                    if error:
                        break
            else:
                yield [F[y] for y in range(b)]
                continue
            row = reads.row((error & -error).bit_length()-1)
            signs = [1-2*bit(row, obs[y]) if y in obs else 0 for y in range(b)]
            for x, w in enumerate(walsh(signs)):
                if 2*abs(w) >= b:
                    bad = {y for y in obs if ((w < 0) ^ dot(x, y)) != bit(row, obs[y])}
                    new = set(hull(R | bad))
                    assert R < new
                    todo.append(new)


def frequencies(F, S):
    """Recover and verify all affine rows on an ordered flat."""
    a = F[S[0]]
    diffs = [F[S[u]] ^ a for u in units(len(S))]
    assert extend(a, diffs) == [F[y] for y in S]
    freq = [pack(bit(v, i) for v in diffs) for i in range(len(F))]
    assert Counter(freq) == {x: len(F)//len(S) for x in range(len(S))}
    return freq


def charts(steps):
    """Only the slope permutations of (1) and (5) enter the addresses."""
    S = set()
    for p in reversed(range(len(steps))):
        D, q, F = steps[p]
        if q is None or not S <= D:
            break
        S.update(D)
    L = hull(S | D)
    V = range(len(F))
    fibers = defaultdict(list)
    for x in V:
        fibers[pack(dot(x, L[u] ^ L[0]) for u in units(len(L)))].append(x)
    X = [fibers[f].pop() for f in frequencies(F, L)]
    yield X
    suffix = 0
    for D, q, _ in reversed(steps[p+1:]):
        suffix ^= q
        d = min(D)
        perp = [h for h in V if all(not dot(h, y ^ d) for y in D)]
        for j in independent(perp):
            Y = [x ^ (perp[j]*bit(suffix, i)) for i, x in enumerate(X)]
            assert sorted(Y) == list(V)
            yield Y


def representatives(group, features):
    def quadratic(v):
        # Blocks v_i * v, including the constant feature.
        v = 2*v+1
        return sum(v << (width*i) for i in range(v.bit_length()) if bit(v, i))
    width = 1+max(features[i].bit_length() for i in group)
    return [group[j] for j in independent(quadratic(features[i]) for i in group)]


def comparisons(steps, checking):
    D, _, F = steps[-1]
    n = len(F)
    k = n.bit_length()-1
    V = range(n)
    # Batch as bit masks of parameter indices per physical row.
    hits = [pack(x.bit_count()+y.bit_count() <= k+5 for y in V) for x in V]
    schedule = [0]*n
    extra = checking and len(steps) > 1
    if extra:
        basis = [F[j] for j in independent(F)]
        factors = [pack(bit(v, i) for v in basis) for i in V]
        A = hull(D)
    for X in charts(steps):
        for i, x in enumerate(X):
            schedule[i] |= hits[x]
        if extra:
            features = [n*f + x for f, x in zip(factors, X)]
            groups = defaultdict(list)
            for i, x in enumerate(X):
                groups[pack(dot(x, A[u] ^ A[0]) for u in units(len(A)))].append(i)
            for group in groups.values():
                mask = 0
                for i in group:
                    mask |= hits[X[i]]
                for i in representatives(group, features):
                    schedule[i] |= mask
    return schedule


class Defect(Exception):
    """The certificate is a fully read physical line."""


class Reads:
    def __init__(self, n, probe, checking):
        self.V = range(n)
        self.probe = probe
        self.checking = checking
        self.sums_only = []
        self.signs = 0
        self.P = []

    def start(self):
        self.signs = self.row(0)
        labels = self.separate()
        self.initial_pivots = len(self.P)
        return labels

    def abnormal(self, v):
        n = len(self.V)
        return n-2*v.bit_count() != isqrt(n)

    def row(self, i):
        v = pack(self.probe(i, j) for j in self.V)
        if self.checking and self.abnormal(v):
            raise Defect('row', i, v)
        return v ^ self.signs

    def restore(self, j, v):
        return v ^ (((1 << len(self.V))-1) * bit(self.signs, j))

    def col(self, j):
        v = pack(self.probe(i, j) for i in self.V)
        if self.checking and self.abnormal(v):
            raise Defect('column', j, v)
        return self.restore(j, v)

    def separate(self, F=None):
        while True:
            labels = {}
            for j in self.V:
                z = pack(bit(r, j) if F is None else bit(F[j], i) for i, r in self.P)
                if z in labels:
                    a = labels[z]
                    v = (self.col(j) ^ self.col(a)) if F is None else (F[j] ^ F[a])
                    assert v
                    i = (v & -v).bit_length()-1
                    self.P.append((i, self.row(i)))
                    break
                labels[z] = j
            else:
                return labels


def follow(reads, F):
    V = set(reads.V)
    steps = [(V, None, F)]
    while True:
        pred = reads.separate(F)
        obs = reads.separate()
        match = {y: obs[z] for z, y in pred.items() if z in obs}
        H = V - match.keys()
        H1 = {y for y, j in match.items()
              if reads.checking and reads.abnormal(reads.restore(j, F[y]))}
        schedule = comparisons(steps, reads.checking)
        failed = set()
        for i, ys in enumerate(schedule):
            for y, j in match.items():
                if bit(ys, y) and (reads.probe(i, j) ^ bit(reads.signs, j)) != bit(F[y], i):
                    failed.add(y)
        D = set(hull(H | H1))
        if H1 and not H and not failed:
            reads.sums_only.append(len(H1))
        for y in sorted(failed):
            if y not in D:
                if reads.checking:
                    reads.col(match[y])
                D = set(hull(D | {y}))
        if not D:
            return steps, match
        if len(steps) >= len(V).bit_length():
            return None
        sub = {z: j for z, j in obs.items() if z not in pred or pred[z] in D}
        assert len(sub) == len(D)
        fits = list(recover(reads, sub, len(reads.P), 8))
        if not fits:
            return None
        G, = fits
        A = hull(D)
        q = F[A[0]] ^ G[0]
        new = F.copy()
        if {F[y] ^ q for y in D} == set(G):
            for y in D:
                new[y] ^= q
        else:
            q = None
            for y, v in zip(A, G):
                new[y] = v
        F = new
        steps.append((D, q, F))


def pieces(steps):
    inner = set()
    for D, _, F in reversed(steps):
        outer = set(hull(inner | D))
        rest = outer
        while inner and rest != inner:
            h = next(h for h in range(len(F)) if len({dot(h, y) for y in inner}) == 1
                     and len({dot(h, y) for y in rest}) == 2)
            part = {y for y in rest if dot(h, y ^ min(inner))}
            yield hull(part)
            rest = rest - part
        if not inner:
            yield hull(outer)
        inner = outer


def final_batch(steps, match):
    F = steps[-1][2]
    for A in pieces(steps):
        l = len(A).bit_length()-1
        freq = frequencies(F, A)
        yield {match[y]: pack(x.bit_count()+t.bit_count() <= l for x in freq)
               for t, y in enumerate(A)}


def check_batch(reads, batch, raw):
    failures = [j for piece in batch for j, mask in piece.items() for i in reads.V
                if bit(mask, i) and reads.probe(i, j) != bit(raw[j], i)]
    if failures:
        reads.col(failures[0])


def learn(reads):
    labels = reads.start()
    roots = list(recover(reads, labels, len(reads.P), 4))
    assert len(roots) <= 16
    candidates = {}
    pivots = reads.P
    for F in roots:
        reads.P = pivots.copy()
        result = follow(reads, F)
        if result:
            steps, match = result
            raw = [None]*len(F)
            for y, j in match.items():
                raw[j] = reads.restore(j, steps[-1][2][y])
            candidates[tuple(raw)] = result
    while len(candidates) > 1:
        a, b = list(candidates)[:2]
        j = next(j for j in reads.V if a[j] != b[j])
        v = reads.restore(j, reads.col(j))
        candidates = {c: r for c, r in candidates.items() if c[j] == v}
    if candidates:
        raw, (steps, match) = candidates.popitem()
        batch = list(final_batch(steps, match))
        if reads.checking:
            check_batch(reads, batch, raw)
        return raw, steps, batch, len(roots)


# Fixtures and independent checks. No coordinates are given to learn().
def table(n, entry):
    return tuple(pack(entry(i, j) for i in range(n)) for j in range(n))


def transpose(T):
    return table(len(T), lambda i, j: bit(T[i], j))


def validate(T, regular=True):
    n = len(T)
    for axis in (T, transpose(T)):
        assert all(2*(a ^ b).bit_count() == n for a, b in combinations(axis, 2))
        if regular:
            assert all(n-2*a.bit_count() == isqrt(n) for a in axis)


def tensor(n, x, y):
    # Literal R4 tensor, with the two row bits of each pair reversed.
    return sum(2*bit(x, i)+bit(x, i+1) == (y >> i & 3)
               for i in range(0, n.bit_length()-1, 2)) % 2


def oracle(T, checking=True):
    return Reads(len(T), lambda i, j: bit(T[j], i), checking)


def examples():
    R = table(4, lambda x, y: tensor(4, x, y))
    swap = tuple(v ^ 3 if bit(v, 0) != bit(v, 1) else v for v in R)
    assert transpose(swap) == (transpose(R)[1], transpose(R)[0], *transpose(R)[2:])
    validate(swap)
    assert learn(oracle(swap))[0] == swap
    assert {(x, c) for x in range(4) for c in (0, 1)
            if sum(dot(x, y) ^ c ^ (y == 3) for y in range(4)) == 1} == {
                (0, 0), (1, 0), (2, 0), (3, 1)}
    R = table(64, lambda x, y: tensor(64, x, y))
    q = pack(x % 4 == 3 for x in range(64))
    A = tuple(v ^ q if y < 4 else v for y, v in enumerate(R))
    validate(R)
    validate(A, False)
    assert all(((R[0] ^ R[y]) & q) in (0, q) for y in range(4))
    assert sum((a ^ r).bit_count() for a, r in zip(A, R)) == 64
    assert Counter(64-2*r.bit_count() for r in transpose(A)) == {8: 48, 4: 10, 12: 6}
    assert len({pack(bit(v, x) ^ bit(v, 0) for x in units(64)) for v in A}) == 64
    for v in range(4, 64):
        h = next(t for t in units(64) if t >= 4 and t & v)
        X = [x ^ h*bit(q, x) for x in range(64)]
        assert len(set(X)) == 64
        for y in hull([0, 1, 2, v]):
            assert all(bit(A[y], x) ^ bit(A[y], 0) == bit(A[0], x) ^ bit(A[0], 0) ^ dot(X[x], y)
                       for x in range(64))
    assert learn(oracle(A, False))[0] == A

    X = [x ^ 8*(x % 4 == 3) for x in range(256)]
    features = [x + 256*(x % 4 == 3) + 512*f for x, f in enumerate(X)]
    B = table(256, lambda x, y: dot(x, y) ^ (x % 4 == 3 and y < 8))
    validate(B, False)
    for g in range(8):
        reps = representatives([i for i, f in enumerate(X) if f % 8 == g], features)
        assert len(reps) == 16
        for label in (g, g+8):
            mask = sum(1 << i for i in reps if X[i] % 16 == label)
            for y in range(16):
                for z in range(16, 256):
                    assert ((B[y] ^ B[z]) & mask) not in (0, mask)
    print("64 changed cells, 60 extensions, 61440 finer-class ratio checks")


def hidden(T, signed=False):
    rng = Random(len(T))
    rows = rng.sample(range(len(T)), len(T))
    cols = rng.sample(T, len(T))
    r, c = (rng.getrandbits(len(T)) if signed else 0 for _ in range(2))
    return table(len(T), lambda i, j: bit(cols[j], rows[i]) ^ bit(r, i) ^ bit(c, j))


def paths():
    # One private child at c=1, w=3. Swap two rows inside that child,
    # then optionally negate one of its rows.
    def child(x, y, negative):
        private = x % 4 == 3 and y // 16 == 1
        a = x // 4 % 4
        r = x ^ 4 if private and a < 2 else x
        return tensor(64, r, y) ^ (private and negative and a == 2)

    for negative in (False, True):
        T = table(64, lambda x, y: child(x, y, negative))
        validate(T, not negative)
        for signed in (False, True):
            A = hidden(T, signed)
            assert learn(oracle(A, False))[0] == A
        A = hidden(T)
        if negative:
            assert rejects(A)
        else:
            assert learn(oracle(A))[0] == A

    # A half of y < 64, then a four-point flat in that half. Both
    # corrections are constant on the row classes of their domains.
    T = hidden(table(256, lambda x, y: tensor(256, x, y)
                     ^ (y < 32 and x & 19 == 3) ^ (y & ~5 == 10 and x & 5 == 5)))
    validate(T)
    raw, steps, _, _ = learn(oracle(T))
    assert raw == T and [len(D) for D, _, _ in steps] == [256, 32, 4]
    assert [len(list(charts(steps[:i]))) for i in (1, 2, 3)] == [1, 4, 10]
    print("private child at 64, nested updates 32 and 4 at 256, 10 final charts")


def predicted_collision():
    # Permute the low six row bits only on y < 64. In these new
    # coordinates make a balanced switch on y in {8,9,12,13}.
    perm = list(range(64))
    for a, b in [(5, 7), (3, 11), (33, 49), (18, 50), (12, 14)]:
        perm[a], perm[b] = b, a

    def entry(x, y):
        if y >= 64:
            return tensor(256, x, y)
        z = perm[x % 64] + (x & 192)
        return tensor(256, z, y) ^ (y & ~5 == 8 and z & 5 == 5)

    # Force pivot rows including x=76. The first twelve pivots
    # distinguish every observed column but miss four predicted pairs.
    rows = [0, 1, 2, 4, 8, 16, 32, 76, 128, 5, 3, 33, 18]
    cols = [255] + [255 ^ u for u in units(256)]
    rows += sorted(set(range(256)) - set(rows))
    cols += sorted(set(range(256)) - set(cols))
    T = table(256, lambda i, j: entry(rows[i], cols[j]))
    validate(T)
    reads = oracle(T)
    raw, steps, _, roots = learn(reads)
    assert raw == T and roots == 1 and reads.initial_pivots == 12 and len(reads.P) == 13
    assert [len(D) for D, _, _ in steps] == [256, 64, 4] and steps[1][1] is None
    labels = Counter(pack(bit(v, i) for i, _ in reads.P[:12]) for v in steps[1][2])
    assert Counter(labels.values()) == {1: 248, 2: 4}
    print("12 pivots separated the input, a 13th separated the intermediate table")


def rejects(T, final=None):
    try:
        reads = oracle(T)
        if final is None:
            learn(reads)
        else:
            # Fresh scalar access. No preceding whole-line checks.
            check_batch(reads, *final)
    except Defect as e:
        axis, i, v = e.args
        assert v == (T if axis == 'column' else transpose(T))[i]
        assert len(T)-2*v.bit_count() != isqrt(len(T))
        return True
    return False


def cancellation():
    # R is +1 on I x J. Negating I then flipping I x J gives a regular
    # center. Undoing the flip makes every comparison agree with the fit.
    I = pack(x & 21 == 21 for x in range(64))
    order = [63] + [63 ^ u for u in units(64)]
    order += sorted(set(range(64)) - set(order))
    F = table(64, lambda x, j: tensor(64, x, order[j]) ^ bit(I, x))
    T = tuple(v ^ I if y & 42 == 0 else v for y, v in zip(order, F))
    validate(T)
    validate(F, False)
    assert learn(oracle(T))[0] == T
    reads = oracle(F)
    try:
        learn(reads)
    except Defect as e:
        axis, j, v = e.args
        assert axis == 'column' and v == F[j] and 64-2*v.bit_count() == -8
        assert reads.sums_only == [8]
    else:
        raise AssertionError("missed cancelled switch")
    print("all comparisons agreed, predicted sums led to a column of sum -8")


def rectangles():
    # Same quarter-sized replacement. Depending on the pivot rows,
    # four choices arise at the projected stage or at the fitting stage.
    center = table(16, lambda x, y: tensor(16, x, y) ^ (x & 5 == 5 and y & 10 == 10))
    order = [0, 1, 4, 7, 8]
    order += sorted(set(range(16)) - set(order))
    permuted = table(16, lambda i, j: bit(center[j], order[i]))
    T = hidden(center)
    for A, count in [(permuted, 4), (T, 1)]:
        reads = oracle(A)
        labels = reads.start()
        assert len(projected(labels, len(reads.P), 4)) == count
        assert len(list(recover(reads, labels, len(reads.P), 4))) == 4
    validate(T)
    raw, _, batch, _ = learn(oracle(T))
    assert raw == T and sum(map(len, batch)) == len(set().union(*batch)) == 16
    assert sum(m.bit_count() for p in batch for m in p.values()) == 172
    counts = Counter()
    for a in (1, 2, 4, 8, 16):
        for I in combinations(range(16), a):
            mask = sum(1 << i for i in I)
            # A column in the class agrees up to sign on I. No class
            # can exceed 16/a by orthogonality.
            classes = defaultdict(list)
            for j, v in enumerate(T):
                classes[min(mask & v, mask & ~v)].append(j)
            for J in classes.values():
                assert a*len(J) <= 16
                if a*len(J) != 16:
                    continue
                touched = [p for p in batch if p.keys() & set(J)]
                assert all(any(p.get(j, 0) & mask for j in J) for p in touched)
                A = tuple(v ^ mask if j in J else v for j, v in enumerate(T))
                changes = 2*sum(bit(T[j], I[0]) for j in J) != len(J)
                for lines, support in [(transpose(A), I), (A, J)]:
                    wrong = [i for i, v in enumerate(lines) if 16-2*v.bit_count() != 4]
                    assert wrong == (list(support) if changes else [])
                assert rejects(A, (batch, raw)) == changes
                assert rejects(A) == changes
                counts[changes, len(touched) > 1] += 1
    assert counts == {(True, True): 392, (True, False): 100, (False, True): 256, (False, False): 68}
    print("172 final probes at 16, 816 rectangles, 648 crossing, 492 rejected, 324 balanced")


if __name__ == "__main__":
    examples()
    paths()
    predicted_collision()
    cancellation()
    rectangles()
