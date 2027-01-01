"""Exchange two order-three cycles and check an inversion identity exactly."""
from itertools import combinations
from math import prod

from rigidity import check


def correlations(q, squares, x, y):
    """All T(x,y,z) by exact folded convolution in a carry-free base."""
    width = (q.bit_length()+7)//8

    def pack(bits):
        raw = bytearray(width*q)
        for i, bit in enumerate(bits):
            raw[width*i] = bit
        return int.from_bytes(raw, "little")

    a = pack((j-x) % q in squares and (j-y) % q in squares for j in range(q))
    b = pack((-j) % q in squares for j in range(q))
    data = (a*b).to_bytes(2*width*q, "little")

    def digit(i):
        return int.from_bytes(data[width*i:width*(i+1)], "little")

    return [digit(z)+digit(z+q) for z in range(q)]


def replay(q, expected):
    h = next(x for x in range(2, q) if pow(x, 3, q) == 1)
    H = (1, h, h*h % q)
    squares = {x*x % q for x in range(1, q)}
    check(q % 24 == 7 and len(squares) == q//2 and h in squares, "parameters")

    def direct(s, c):
        a = [s*t % q for t in H]
        b = [s*c*H[-i] % q for i in range(3)]
        x, y = a+b+[0], b+a+[0]
        mask = (1 << q)-1
        bits = bytearray((q+7)//8)
        for t in squares:
            bits[t//8] |= 1 << (t % 8)
        sq = int.from_bytes(bits, "little")
        rows = {r: ((sq << r) & mask) | (sq >> (q-r)) for r in x}

        def count(labels, subset):
            common = mask
            for i in subset:
                common &= rows[labels[i]]
            return common.bit_count()

        def moment(labels, subset):
            positive = 0
            for i in subset:
                positive ^= rows[labels[i]]
            return (-1)**len(subset)*(q-2*positive.bit_count())

        def sign(r, j):
            return 1 if (j-r) % q in squares else -1

        first = None
        for k in range(1, 8):
            for subset in combinations(range(7), k):
                if count(x, subset) != count(y, subset) and first is None:
                    first = k
                if 6 in subset or c not in squares:
                    continue
                delta = moment(x, subset)-moment(y, subset)
                if k % 2 == 0:
                    diagonal = sum(prod(sign(x[t], x[i]) for t in subset) for i in subset)
                    check(delta == 2*diagonal, "even moments")
                check(moment(x, subset+(6,))-moment(y, subset+(6,)) == s*delta, "center")
        return first

    for s in (1, -1):
        table = correlations(q, squares, s*h, s*H[2])
        survivors = []
        for c in range(2, q):
            if c not in squares or c != min(c*t % q for t in H):
                continue
            d = pow(c, -1, q)
            if all(table[s*c*t % q] == table[s*d*H[-i] % q] for i, t in enumerate(H)):
                survivors.append(c)
        check(survivors == expected, "cycle exchanges")
        for c in survivors:
            check(direct(s, c) == 5, "first differing intersection")
        for c in (2, 3, 7, 11):
            if c not in H:
                accept = direct(s, c) != 3
                check(accept == (min(c*t % q for t in H) in survivors), "direct exchange")
        print("core", q, "h", h, "s", s, "passing cosets", survivors)


if __name__ == "__main__":
    for prime in (31, 127, 8191, 131071, 524287):
        replay(prime, [3067, 4890] if prime == 8191 else [])
