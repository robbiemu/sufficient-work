"""Test (3) of algebra.md for both signs and every admissible ratio."""

from collections import Counter


def check(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def correlate(f, g):
    """Return sum_k f[k+l] g[k] for each cyclic shift l, |f| <= 1, |g| <= 2."""
    n = len(f)
    width = ((8*n).bit_length()+7)//8  # base strictly larger than any coefficient

    def pack(values):
        return int.from_bytes(b"".join(v.to_bytes(width, "little") for v in values),
                              "little")

    a = pack(x+1 for x in f)
    b = pack(g[-k]+2 for k in range(n))  # k=0 stays at zero
    data = (a*b).to_bytes(2*n*width, "little")
    digits = [int.from_bytes(data[i:i+width], "little")
              for i in range(0, len(data), width)]
    offset = 2*sum(f) + sum(g) + 2*n
    return [digits[i]+digits[i+n]-offset for i in range(n)]


def signed_sums(q, powers, h, s):
    """Columns in generator order. Rows of the result follow P,Q,Z,PQ,PZ,QZ,PQZ."""
    chi = [0]*q
    for k, t in enumerate(powers):
        chi[t] = (-1)**k

    def triple(t, sign):
        return tuple(sign*chi[(t-s*u) % q] or -1 for u in h)

    a = [triple(j, 1) for j in powers]
    p = [x*y*z for x, y, z in a]
    results = []
    for test in ("P", "Q", "Z", "PQ", "PZ", "QZ", "PQZ"):
        f = [a[i][0] * (p[i] if "P" in test else 1) * (chi[j] if "Z" in test else 1)
             for i, j in enumerate(powers)]
        values = [0]*len(powers)
        for sign in (1, -1):
            g = [(y-z) * (x*y*z if "Q" in test else 1)
                 for x, y, z in (triple(t, sign) for t in powers)]
            for i, total in enumerate(correlate(f, g)):
                if chi[powers[i]] == sign:
                    values[i] = total
        results.append(values)
    return dict(zip(powers, zip(*results)))


def check_sums(q, squares, h, s, ratios, sums):
    """Direct signed sums, packing negative signs into bits. XOR multiplies signs."""
    core = sum(1 << j for j in range(q) if j not in squares)
    mask = (1 << q)-1

    def row(r):
        k = r % q
        return ((core << k) & mask) | (core >> (q-k))

    a, b, d = (row(s*u) for u in h)
    p = a ^ b ^ d
    for c in ratios:
        x, y, w = (row(s*c*u) for u in h)
        r = x ^ y ^ w
        factors = (p, r, core, p^r, p^core, r^core, p^r^core)
        totals = tuple(2*((a^w^t).bit_count() - (a^y^t).bit_count()) for t in factors)
        check(totals == sums[c], (q, s, c, totals, sums[c]))


def check_histogram(q, squares, h, s, c, survives):
    """Rebuild both full panels by square membership, including column zero."""
    def histogram(cycle):
        rows = [0] + [s*d*u for d in (1, c) for u in cycle]
        return Counter(tuple(1 if (j-r) % q in squares else -1 for r in rows)
                       for j in range(q))

    left = histogram(h)
    right = histogram([1, h[2], h[1]])
    check((left == right) == survives, (q, s, c, "histograms"))


def replay(q, generator):
    powers = [pow(generator, k, q) for k in range(q-1)]
    check(set(powers) == set(range(1, q)), (q, "generator"))
    h = [i for i in range(1, q) if pow(i, 3, q) == 1]
    check(len(h) == 3, (q, h))
    squares = {x*x % q for x in range(1, q)}
    ratios = [c for c in range(1, q) if c not in h]
    for s in (1, -1):
        sums = signed_sums(q, powers, h, s)
        if (q, s) == (7, 1):
            check(sums[3][0] == -8, "cyclic reversal at q=7")
        check_sums(q, squares, h, s, ratios, sums)
        triples = [c for c in ratios if not any(sums[c][:3])]
        full = [c for c in triples if not any(sums[c])]
        for c in ratios:
            if q <= 127 or c in triples or c in (2, 3, 8, q-1):
                check_histogram(q, squares, h, s, c, c in full)
        print(q, h[1], s, len(ratios), "triples", triples, "full", full)


if __name__ == "__main__":
    for prime, generator in ((7, 3), (31, 3), (127, 3), (8191, 17)):
        replay(prime, generator)
