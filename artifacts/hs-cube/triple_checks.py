"""Finite product-oracle experiments for triples.md. Run with assertions enabled."""

from fractions import Fraction
from math import ceil, isqrt, log, sqrt

import numpy as np


def walsh(x):
    """Integer Walsh sums along the last axis."""
    y = np.array(x, dtype=np.int64, order="C", copy=True)
    for bit in range(y.shape[-1].bit_length() - 1):
        left, right = y.reshape(-1, 2, 1 << bit).transpose(1, 0, 2)
        tmp = left.copy()
        left += right
        np.subtract(tmp, right, out=right)
    return y


def parity(x):
    return 1 - 2 * (np.bitwise_count(x).astype(np.int64) & 1)


def pairs(x):
    # Pair bits (0, 1), (2, 3), ... . The bent dual exchanges adjacent bits.
    return parity(x & (x >> 1) & 0x55555555)


def peak(x):
    return int(abs(x).max())


class Products:
    """Count ordinary and check-only products in the original coordinates."""

    def __init__(self, name, n, apply):
        self.name, self.n, self.apply = name, n, apply
        self.counts = [0] * 4

    def __call__(self, x, tr=False, check=False):
        self.counts[2 * check + tr] += 1
        assert x.shape == (self.n,) and x.dtype == np.int64
        assert peak(x) <= self.n**2
        return self.apply(x, tr)

    def line(self, p, tr=False, check=False):
        e = np.zeros(self.n, dtype=np.int64)
        e[p] = 1
        return self(e, not tr, check)

    def report(self, expected):
        print(self.name, "F T checkF checkT", *self.counts, "scalar 0")
        assert self.counts == expected


def grouped(code, values, width):
    bins = np.zeros(width, dtype=np.int64)
    np.add.at(bins, code, values)
    return bins


def trial(code, t):
    """Stable pairing, with a finite conditional-expectation fallback."""
    n, width = code.size, 1 << t
    order = code.argsort(kind="stable")
    size = np.bincount(code, minlength=width)
    ends = size.cumsum()
    word = np.ones(n, dtype=np.int64)
    rank = np.arange(n) - (ends - size)[code[order]]
    word[order[rank % 2 == 1]] = -1
    left = order[ends[size % 2 == 1] - 1]
    if left.size == width:
        word[left] = pairs(np.arange(width) >> (t % 2))
    elif left.size:
        beta = sqrt(2 * log(4 * width) / left.size)
        sums = np.zeros(width, dtype=np.int64)
        for j in left:
            col = parity(code[j] & np.arange(width))
            if col @ np.sinh(beta * sums) > 0:
                word[j] = -1
            sums += word[j] * col
    return word


def shifts(hist):
    G, B = hist.shape
    n = G * B // 2
    errors = walsh(hist.T).T
    errors[0] -= n // B
    bad = (8 * isqrt(B) * abs(walsh(errors * pairs(np.arange(B)))) > n)
    weights = np.ones_like(hist)
    kernel = walsh(bad)
    result = []
    for _ in range(32):
        scores = walsh((kernel * walsh(weights)).sum(axis=0))
        z = int(scores.argmin())
        result.append(z)
        weights *= 1 + bad[:, np.arange(B) ^ z]
        if int(weights.max()) ** 8 < 2 ** len(result):
            return result
    raise AssertionError("finite shifts failed the hit-count test")


def decode(A, anchor, code, B, low):
    # Move 'low' low bits past the prefix, keeping the original word order.
    n, G = A.n, 2 * A.n // B
    v = (code >> low) % B
    u = (code // (B << low) << low) + code % (1 << low)
    hist = np.bincount(u * B + v, minlength=2*n).reshape(G, B)
    schedule = shifts(hist)
    base = anchor * pairs(v)
    matches = np.zeros(n, dtype=np.int64)
    labels = np.full(n, -1, dtype=np.int64)
    for g in range(G):
        block = base * parity(g & u)
        hits = np.zeros(n, dtype=np.int64)
        prefix = np.zeros(n, dtype=np.int64)
        replies = {}

        def response(z):
            if z not in replies:
                replies[z] = A(block * parity(z & v))
            return replies[z]

        for z in schedule:
            hits += 2 * isqrt(B) * abs(response(z)) > n
        take = 2 * hits > len(schedule)
        matches += take
        if not take.any():
            continue
        for j in range(B.bit_length() - 1):
            votes = np.zeros(n, dtype=np.int64)
            for z in schedule:
                flip = response(z) * response(z ^ (1 << (j ^ 1))) < 0
                votes += flip ^ bool(z & (1 << j))
            prefix += (2 * votes > len(schedule)) << j
        original = (g >> low) * (B << low) + (prefix << low) + g % (1 << low)
        labels[take] = original[take]
    distinct = np.unique(labels[matches == 1])
    missing = int(np.setdiff1d(np.arange(2*n), distinct)[0])
    print("decoder", B, G, schedule, "max multiplicity", hist.max(),
          "distinct assignments", distinct.size, "missing", missing)
    return missing, labels, matches


def grow(A, B=None, low=0, forced=()):
    n = A.n
    k, h = n.bit_length() - 1, ceil(sqrt(n))
    M, D = sqrt(2*n*log(8*n)), (k+1)*h
    L = M + 2*D
    assert L < n - 2*h
    anchor = A.line(0)
    code = np.zeros(n, dtype=np.int64)
    generators, peaks = [], []
    for t in range(k+1):
        s = A.line(forced[t], check=True) if forced else anchor * trial(code, t)
        assert peak(walsh(grouped(code, anchor*s, 1 << t))) <= M
        y = A(s)
        p = int(abs(y).argmax())
        peaks.append(peak(y))
        if peaks[-1] <= L:
            assert not forced and B is None
            print(A.name, "growth", peaks)
            return s, y
        assert not forced or p == forced[t]
        row = A.line(p)
        generators.append((p, row))
        code += (row * anchor < 0) << t
    print(A.name, "growth", peaks, "L", round(L, 3))
    bias = walsh(np.bincount(code, minlength=2*n))
    assert peak(bias[1:]) < n - 2*D
    large = np.flatnonzero(abs(bias[1:]) > 2*D)
    if large.size:
        missing = int(large[0]) + 1
        assert B is None and missing == n+3
        print("bias", int(bias[missing]), "missing", missing)
    else:
        missing, labels, matches = decode(A, anchor, code, B, low)
        # Check the assigned rows for these two explicit fixtures.
        if forced:
            expected = np.arange(n//2)
            expected[3*256:4*256] ^= (1 << 11) ^ (3*256)
            expected[5*256:6*256] ^= (1 << 12) ^ (5*256)
            assert np.array_equal(labels[:n//2], expected)
            assert np.all(matches[:n//2] == 1) and not matches[n//2:].any()
            assert missing == 768
        else:
            a, b = divmod(np.arange(n), 4096)
            expected = b*8 + np.where(a == 6, n, a)
            assert np.array_equal(labels[a != 3], expected[a != 3])
            assert np.array_equal(matches, ((a != 3) | (b < 16)).astype(int))
            assert missing == 3
    far = A(anchor * parity(missing & code), check=True)
    assert peak(far) < n - 2*D
    current, index, sign = anchor, 0, 1
    for bit, (p, row) in enumerate(generators):
        if not (missing >> bit) & 1:
            continue
        s = current * row * anchor
        y = A(s)
        q = int(abs(y).argmax())
        if peak(y) < n - 2*h:
            assert len({0, index, p, q}) == 4
            assert (peak(y) > L) == (not forced)
            # The bias fixture returns before the final selected generator.
            assert np.array_equal(sign*y, far) == (missing < (2 << bit))
            print("triple", (0, index, p), "maximizer", q, "peak", peak(y))
            return sign*s, sign*y
        sign = int(np.sign(y[q]))
        current, index = sign * A.line(q), q
    raise AssertionError("replacement chain reached the missing word")


def residual(A, data, K, tr=False):
    z, y = data
    n = A.n
    # Keep n times the residual and n times its denominator.
    assert int(y @ y) == n*n
    heavy = y*y > K*K*n
    mass = int(y[heavy] @ y[heavy])
    u = n*z - A(y*heavy, not tr)
    small = y * ~heavy
    assert np.array_equal(A(u, tr, check=True), n*small)
    assert int(u @ u) == n*(n*n-mass)
    C = max(n, peak(u), K*n)
    assert n*peak(small)**2 <= C*C
    print("T" if tr else "F", "peak", peak(y), "word length²", Fraction(n*n, peak(y)**2),
          "K", K, "heavy", heavy.sum(), Fraction(mass, n*n),
          "input peak", Fraction(peak(u), n), "C", Fraction(C, n),
          "length²", Fraction(int(u @ u), C*C))
    return u, small, C


def triple(A, ids, tr=False):
    z = np.prod([A.line(p, tr) for p in ids], axis=0)
    return z, A(z, tr)


def twisted(sigma):
    def apply(x, tr):
        signs = sigma.T if tr else sigma
        inner = walsh(x.reshape(signs.T.shape)).T
        return walsh(signs * inner).ravel()
    return apply


def overlaps(A, y, ids, offsets, expected, tr=False):
    # Compare whole supports as well as the heavy sets at K=2.
    result = []
    for d in offsets:
        w = triple(A, (0, ids[1], ids[2] ^ d), tr)[1]
        assert np.array_equal(abs(w), abs(y)[np.arange(A.n) ^ d])
        full = np.count_nonzero((y != 0) & (w != 0))
        heavy = np.count_nonzero((y*y > 4*A.n) & (w*w > 4*A.n))
        result.append((int(full), int(heavy)))
    print("size", np.count_nonzero(y), "offsets", offsets, "intersections", result)
    assert result == expected


def biased():
    sigma = np.ones((4, 4096), dtype=np.int64)
    sigma[3] = pairs(np.arange(4096))
    sigma[3, :1536] = 1
    A = Products("bias", sigma.size, twisted(sigma))
    answer = grow(A)
    u, _, C = residual(A, answer, 2)
    assert peak(answer[1]) == 6144 and int(u @ u) == 1404*C*C
    overlaps(A, answer[1], (0, 4096, 8192), (1, 512, 1024),
             [(3072, 512), (3076, 520), (2056, 8)])
    residual(A, triple(A, (0, 4, 8), True), 2, True)
    A.report([24, 28, 2, 1])


def intermediate():
    sigma = np.ones((8, 4096), dtype=np.int64)
    sigma[6] = pairs(np.arange(4096))
    sigma[3] = pairs(np.arange(4096) % 16)
    sigma[3, 8:16] *= -1
    A = Products("twisted", sigma.size, twisted(sigma))
    answer = grow(A, B=4096, low=3)
    u, small, C = residual(A, answer, 2)
    assert peak(answer[1]) == 8192 and 4*int(u @ u) == 255*C*C
    overlaps(A, answer[1], (0, 4096, 8192), (1, 4, 16),
             [(2056, 16), (16, 16), (2048, 0)])
    opposite = triple(A, (0, 8, 16), True)
    residual(A, opposite, 2, True)
    overlaps(A, opposite[1], (0, 8, 16), (1, 2, 4), [(0, 0), (4, 4), (0, 0)], True)
    assert A.counts == [810, 32, 2, 1]
    two_caps(A, u, small, C)
    A.report([813, 34, 2, 1])


def two_caps(A, u, small, C):
    # J is full. At lambda=-1, q=32, h=1/16 the Walsh twist is the
    # constant character on R and the high bit everywhere else.
    n = A.n
    y = A(u)
    assert np.array_equal(y, n*small)
    for inside in (True, False):
        R = (np.arange(n) < n//2) == inside
        # The off-R component of C_0 v lies on the allowed slice q/2.
        tmp = A(y * ~R, True)
        assert np.all(tmp % n == 0)
        w = tmp // n
        assert max(peak(u), peak(w)) <= C
        image = A(w)
        peaks = [max(peak(np.where(R, y, t*y) + sign*t*image)
                     for t in (-1, 1)) for sign in (1, -1)]
        ratios = [Fraction(p, C*isqrt(2*n)) for p in peaks]
        length = Fraction(int(u @ u + w @ w), C*C)
        score = Fraction(int(y @ np.where(R, y, -y)), int(y @ y))
        passed = ratios[0] <= 1 and ratios[1] <= Fraction(1, 16)
        assert passed == (not inside) and score == (1 if inside else -1)
        print("two caps", *ratios, "length²", length, "score", score, "pass", passed)


def duplicate():
    # Two nontrivial independent twists, with the fourth v bit never read.
    y, x = divmod(np.arange(256), 16)
    sigma = np.ones((16, 256), dtype=np.int64)
    sigma[3] = parity(x & y)
    sigma[5] = parity(x & ((2*y % 16) ^ (3 * (y >> 3))))
    A = Products("prescribed", sigma.size, twisted(sigma))
    forced = [1 << i for i in range(11)] + [3*256, 5*256]
    z, response = grow(A, B=4, forced=forced)
    assert peak(response) == 256
    residual(A, (z, response), 4)
    residual(A, triple(A, (0, 16, 256), True), 4, True)
    A.report([3091, 17, 2, 14])


def planted(n, rng):
    m = n // 8
    p = np.arange(m)
    p[64:] = rng.permutation(p[64:])
    inv = p.argsort()

    def apply(x, tr):
        u, v = x.reshape(2, -1)
        if tr:
            return np.r_[walsh(u+v), walsh((u-v).reshape(4, m)[:, inv].ravel())]
        a, b = walsh(u), walsh(v).reshape(4, m)[:, p].ravel()
        return np.r_[a+b, a-b]
    return apply


def spread(rng):
    # GF(64) modulo X^6+X+1. Check the line partition directly.
    lines = np.full(4096, -1)
    lines[:64] = 64
    for m in range(64):
        x = np.arange(1, 64)
        y = np.zeros_like(x)
        for bit in range(5, -1, -1):
            y = (2*y % 64) ^ (3 * (y >> 5)) ^ (x * ((m >> bit) & 1))
        ids = 64*x + y
        assert np.all(lines[ids] == -1)
        lines[ids] = m
    assert lines.min() == 0
    f = rng.permutation(np.r_[np.ones(33, int), -np.ones(32, int)])[lines]
    f[0] = 1
    spectrum = walsh(f)
    assert np.all(abs(spectrum) == 64)
    return lambda x, tr: walsh(spectrum * walsh(x)) // 4096


def controls():
    rng = np.random.default_rng(49251)
    n = 4096
    p, q = rng.permutation(n), rng.permutation(n)
    a, b = rng.choice([-1, 1], (2, n))

    def signed(x, tr):
        if tr:
            return b * walsh((a*x)[p.argsort()])[q.argsort()]
        return a * walsh((b*x)[q])[p]

    c = pairs(np.arange(64)) < 0
    sigma = 1 - 2 * np.outer(c, c)
    for name, apply in [("Walsh", lambda x, tr: walsh(x)), ("signed", signed),
                        ("planted", planted(n, rng)), ("spread", spread(rng)),
                        ("bent", twisted(sigma))]:
        A = Products(name, n, apply)
        z, response = grow(A)
        expected = {"Walsh": 64, "signed": 228, "planted": 64, "spread": 368, "bent": 512}
        assert peak(response) == expected[name]
        assert np.array_equal(A(response, True, check=True), n*z)
        print("length²", Fraction(n*n, peak(response)**2))
        for tr in (False, True):
            ids = (0, 64, 128) if name == "bent" else (0, 1, 2)
            if name == "planted":
                ids = (0, 1, 2048) if tr else (0, 64, 128)
            product = triple(A, ids, tr)
            residual(A, product, 2, tr)
            if name == "bent":
                assert np.array_equal(np.flatnonzero(product[1]), np.arange(192, 256))
                residual(A, product, 8, tr)
        count = {"Walsh": 18, "signed": 6, "planted": 18, "spread": 6, "bent": 19}[name]
        A.report([count, count, 2, 3] if name == "bent" else [count, count, 1, 2])


if __name__ == "__main__":
    controls()
    duplicate()
    biased()
    intermediate()
