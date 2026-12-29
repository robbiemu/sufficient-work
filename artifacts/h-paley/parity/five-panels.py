"""Physical columns for both exceptional signs, the two cells, and exact ties."""
from collections import Counter
from itertools import combinations
from math import isqrt

from five import require


def extension(p, degree):
    """Build a polynomial field by demanding one full orbit under multiplication by X."""
    q = p**degree
    digits = [tuple(v//p**i % p for i in range(degree)) for v in range(q)]

    def encode(a):
        return sum(p**i*(v % p) for i, v in enumerate(a))

    def add(x, y):
        return encode(u+v for u, v in zip(digits[x], digits[y]))

    for relation in digits[1:]:
        if not relation[0]:
            continue

        def shift(n):
            a = digits[n]
            return encode(v+a[-1]*w for v, w in zip((0,)+a[:-1], relation))

        powers = [1]
        while len(powers) < q:
            n = shift(powers[-1])
            if n == 1:
                break
            powers.append(n)
        if len(powers) == q-1 and set(powers) == set(range(1, q)) and shift(powers[-1]) == 1:
            return q, add, powers[::2]
    raise ValueError((p, degree))


def entries(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length()-1
        mask -= low


def census(q, add, squares):
    row = [sum(1 << add(a, x) for x in squares) for a in range(q)]
    require(all((row[a] >> b ^ row[b] >> a) & 1 for a, b in combinations(range(q), 2)), q)
    a, b = row[:2]
    count = Counter()
    for i in entries(a & b):
        c = row[i]
        for j in entries(a & c & ~2):
            d = row[j]
            second = not ((b >> j) & 1)
            choices = b & c & d & ~1
            for l in entries(choices & (~a if second else a)):
                e = row[l]
                n = 1+(a & b & c & d & e).bit_count()
                if not second:
                    u = (a & (b ^ c) & (d ^ e)).bit_count()
                    v = (e & (a ^ b) & (c ^ d)).bit_count()
                    val = n+3+(a & b & e).bit_count()+(b & c & e).bit_count()+(c & d & e).bit_count()
                    # Keep -+-++ separate from -+-+-. They can have different counts.
                    cell = (b & d & e & ~(a | c)).bit_count()
                    neighbor = (b & d & ~(a | c | e)).bit_count()
                    require(val % 2 == (u*v) % 2 == cell % 2 == neighbor % 2, (q, i, j, l))
                    if (q, i, j, l) == (31, 2, 9, 10):
                        require((cell, neighbor) == (2, 0), "two cells")
                    if (q, i, j) == (31, 5, 2) and l in (9, 10):
                        require((n, u*v % 2) == ((2, 0) if l == 9 else (1, 1)), "product")
                else:
                    def parity(*xs):
                        return (3+sum(x.bit_count() for x in xs)) % 2
                    f = parity(a & b & c, a & c & e, c & d & e)
                    g = parity(a & c & d, a & d & e, b & d & e)
                    h = parity(a & b & d, a & b & e, b & c & e)
                    require(n % 2 == ((q+1)//4 + f*g + g*h + h*f) % 2, (q, i, j, l))
                count[second] += 1
    return count


def exact():
    q = 3167
    labels = (0, 1, 97, 1478, 2366)
    squares = {x*x % q for x in range(1, q)}
    cells = Counter(sum(1 << j for j, a in enumerate(labels) if (x-a) % q in squares)
                    for x in range(q))
    cells[31] += 1
    mask = sum(1 << i for i, (a, b) in enumerate(combinations(labels, 2))
               if (b-a) % q not in squares)
    require(mask == 582 and len(cells) == 32 and set(cells.values()) == {99}, "odd balanced")
    q = 131
    squares = {x*x % q for x in range(1, q)}

    def plus(a):
        return {(x+a) % q for x in squares} | {q}

    fixed = list(map(plus, (0, 1, 7, 41)))
    for x, n in ((86, 5), (93, 4)):
        y = plus(x)
        require([x in f for f in fixed] == [False, False, False, True], "signs")
        for s, counts in ((2, [18, 15, 17, 15, 18, 17]), (3, [8, 9, 8, 9]), (4, [n])):
            require([len(y.intersection(*g)) for g in combinations(fixed, s)] == counts, (x, s))


if __name__ == "__main__":
    total = Counter()
    for q in range(7, 212, 4):
        if all(q % i for i in range(2, isqrt(q)+1)):
            total += census(q, lambda x, y: (x+y) % q, {x*x % q for x in range(1, q)})
    for p, d in ((3, 3), (3, 5), (7, 3)):
        total += census(*extension(p, d))
    require(total == {False: 189003, True: 212322}, total)
    exact()
    print("transitive", total[False], "cycle between singletons", total[True])
