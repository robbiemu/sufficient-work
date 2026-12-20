"""Detect corrupted lines by sampling Walsh labels, after signed panel alignment."""

from alignment_check import Oracle, dot, fixture, recover
from partition_check import walsh


def sample_check(k, sample, r):
    """A sufficient exact support bound, including the error margin."""
    d = 1 << k
    peak = max(map(abs, walsh([int(v in sample) for v in range(d)])[1:]))
    n = len(sample)
    assert n - r * peak > 2 * r * (r + 1)
    return n, peak


def sampled_recovery():
    k, s = 10, 4
    d, r = 1 << k, 3 * s
    table, x, y = fixture(k)
    probe = Oracle(table)
    u, b, labels, t = recover(k, s, probe)
    start = probe.charged
    # An efficient smaller option here than the asymptotic field sample.
    sample = {i for i in range(d) if not dot(i >> 5, i & 31)}
    n, peak = sample_check(k, sample, r)
    assert (n, peak) == (528, 16)
    indices = range(d)
    rows = [i for i in indices if u[i] in sample]
    cols = [j for j in indices if labels[j] in sample]

    def predicted(i, j):
        return b[i] ^ t[j] ^ dot(u[i], labels[j])

    row_errors = [sum(probe(i, j) != predicted(i, j) for j in cols) for i in indices]
    col_errors = [sum(probe(i, j) != predicted(i, j) for i in rows) for j in indices]
    flagged_r = {i for i in indices if row_errors[i] > r}
    flagged_c = {j for j in indices if col_errors[j] > r}
    assert len(flagged_r) <= 2 * s and len(flagged_c) <= 3 * s
    mark = probe.charged
    fixed_r = {i: bytes(probe(i, j) for j in indices) for i in flagged_r}
    fixed_c = {j: bytes(probe(i, j) for i in indices) for j in flagged_c}

    def answer(i, j):
        if i in fixed_r:
            return fixed_r[i][j]
        if j in fixed_c:
            return fixed_c[j][i]
        return predicted(i, j)

    end = probe.charged
    assert start < mark <= end < d * d
    # Only the test harness sees the full table or latent switch positions.
    assert x[0] == 0 and y[0] == 3
    unprotected = [row_errors[i] for i in indices if i not in flagged_r]
    unprotected += [col_errors[j] for j in indices if j not in flagged_c]
    assert 0 < max(unprotected) <= r
    assert all(answer(i, j) == table[i][j] for i in indices for j in indices)
    assert end == sum(map(sum, probe.seen)) == probe.charged
    print("sample", n, "bias numerator", peak, "bound numerator", n - r * peak)
    print(
        "flagged", len(fixed_r), len(fixed_c), "max unflagged errors", max(unprotected)
    )
    print("probe counts", start, mark, end, "checked", d * d)


def samples(k, n):
    assert k >= 2 * n
    q = 1 << n

    def mod(x, p):
        while x.bit_length() >= p.bit_length():
            x ^= p << (x.bit_length() - p.bit_length())
        return x

    p = next(
        g for g in range(q, 2 * q) if all(mod(g, f) for f in range(2, 2 << (n // 2)))
    )

    def times(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            y >>= 1
            x <<= 1
        return mod(z, p)

    out = set()
    for a in range(q):
        for b in range(q):
            value = a | (b << n)
            u = b
            for i in range(2 * n, k):
                u = times(u, a)
                value |= (u & 1) << i
            out.add(value)
    assert len(out) == q * q
    return out


def field_check(k, h):
    q = 1 << h
    sample = samples(k, h)
    w = walsh([int(i in sample) for i in range(1 << k)])
    assert w[0] == q * q and not any(w[1 : q * q])
    peak = max(map(abs, w[1:]))
    assert peak <= (k - 2 * h) * q
    print("field sample", k, h, len(sample), "maximum", peak)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for h in range(2, 7):
        field_check(2 * h, h)
        field_check(2 * h + 2, h)
    sampled_recovery()
