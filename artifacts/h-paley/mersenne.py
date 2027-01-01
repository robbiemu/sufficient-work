"""Check the identities behind the Mersenne orbit argument on small primes."""
from collections import Counter
from math import gcd, isqrt

from rigidity import check


def jacobi(a, b):
    """Binary Jacobi algorithm on an odd positive denominator."""
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if b % 8 in (3, 5):
                sign = -sign
        if a % 4 == b % 4 == 3:
            sign = -sign
        a, b = b % a, a
    return sign if b == 1 else 0


def replay(p):
    q = (1 << p)-1
    check(all(q % i for i in range(2, isqrt(q)+1)), "Mersenne prime")
    squares = {x*x % q for x in range(1, q)}
    orbit = [1 << i for i in range(p)]
    m = (p-1)//2
    d = {i for i in range(p) if (1-orbit[i]) % q in squares}
    check(d == {-pow(i, -1, p) % p for i in range(1, m+1)}, "diagonal")
    symmetries = [(a, b) for a in range(1, p) for b in range(p)
                  if {(a*i+b) % p for i in d} == d]
    if p >= 13:
        check(symmetries == [(1, 0)], "affine stabilizer")
    # Direct intersections using translations of the square indicator.
    flags = bytearray((q+7)//8)
    for x in squares:
        flags[x//8] |= 1 << (x % 8)
    square = int.from_bytes(flags, "little")
    mask = (1 << q)-1

    def row(x):
        x %= q
        return ((square << x) & mask) | (square >> (q-x))

    def t(a, b, c):
        return (row(a) & row(b) & row(c)).bit_count()

    odd = 0
    for i in range(1, p):
        inv = pow(i, -1, p)
        check((orbit[i]-1 in squares) == (inv <= m), "character sign")
        expected = min(inv, p-inv) <= p//4
        for s in (1, -1):
            check(t(0, s, s*orbit[i]) % 2 == expected, "center parity")
        odd += expected
    check(odd == 2*(p//4), "odd triples at the center")
    pair = t(1, 2, 4), t(-1, -2, -4)
    check(sum(pair) == (q-3)//4 and pair[0] != pair[1], "negation")
    if p == 7:
        def counts(s, j):
            return [t(s, s*pow(2, c, q), s*pow(2, c*j, q)) for c in range(1, 7)]
        check(counts(1, 2) == [13, 14, 14, 14, 14, 13], "positive slopes")
        check(counts(-1, 2) == [18, 17, 16, 16, 17, 18], "negative slopes")
        check(counts(1, 3)[::5] == [14, 16] and counts(-1, 3)[::5] == [16, 14], "reversal")
    if p == 13:
        check(d == {2, 3, 4, 5, 6, 12} and pair == (1028, 1019), "example")

    if p <= 13:
        def reflect(word):
            return word[:1]+word[:0:-1]

        def complement(word):
            return tuple(not b for b in word)

        for s in (1, -1):
            def word(j):
                return tuple((j-s*x) % q in squares for x in orbit)
            hist = Counter(word(j) for j in range(q))
            diag = Counter(word(s*x) for x in orbit)

            def difference(counts, w):
                rev = reflect(w)
                return counts[w]+counts[complement(w)]-counts[rev]-counts[complement(rev)]

            for i in range(1 << p):
                w = tuple(bool(i & (1 << j)) for j in range(p))
                check(difference(hist, w) == difference(diag, w), "off-diagonal cancellation")
            reversible = all(hist[w] == hist[reflect(w)] for w in hist)
            check(reversible == (p <= 5), "reflection")
    print("Mersenne exponent", p, "odd triples", odd, "negation", pair)


def other_prime():
    # In the larger prime family even eight rows can be ambiguous.
    q = 463
    squares = {i*i % q for i in range(1, q)}
    cycle = [pow(34, i, q) for i in range(7)]
    check(len(set(cycle)) == 7 and pow(34, 7, q) == 1, "order seven")

    def hist(labels):
        return Counter(tuple((j-r) % q in squares for r in labels) for j in range(q))

    check(hist([0]+cycle) == hist([0, 1]+cycle[:0:-1]), "eight-row match")
    print("core 463, reflected eight", [0]+cycle)


if __name__ == "__main__":
    for b in range(2, 81):
        for a in range(1, b):
            if gcd(a, b) == 1:
                sign = jacobi(2**a-1, 2**b-1)
                check((1 if 2*pow(a, -1, b) <= b else -1) == sign, "reciprocity")
    for exponent in (3, 5, 7, 13, 17, 19):
        replay(exponent)
    other_prime()
