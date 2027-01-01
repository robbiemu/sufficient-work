"""Local obstruction in higher.md and direct matrix samples in larger genera."""
from itertools import combinations
from random import Random

from five import labelings, require


def orientation(k, m):
    t = [[0]*k for _ in range(k)]
    for d, (i, j) in enumerate(combinations(range(k), 2)):
        t[i][j] = (m >> d) & 1
        t[j][i] = 1-t[i][j]
    return t


def deletion(t, p, i, j):
    r = [x[-1] for x in t]

    def entry(a, b):
        return 1 ^ t[a][b] ^ r[a] ^ r[b]

    return r[p] ^ (entry(i, p) & entry(p, j)) ^ (entry(i, j) & (t[p][i] ^ t[p][j])) ^ (
        r[i] & (1 ^ r[j]))


def constant(t):
    for p in range(len(t)-1):
        values = {deletion(t, p, i, j) for i, j in combinations(range(len(t)-1), 2)
                  if p not in (i, j)}
        if len(values) > 1:
            return False
    return True


def census():
    exceptional = labelings()
    for k in (5, 6):
        n = 1 << (k*(k-1)//2)
        count = 0
        for mask in range(n):
            t = orientation(k, mask)
            test = constant(t)

            def cycle(a, b, c):
                return int(t[a][b] == t[b][c] == t[c][a])

            for p in range(k-1):
                others = [x for x in range(k-1) if x != p]
                for i, j in combinations(others, 2):
                    direct = t[p][-1] ^ cycle(p, i, j) ^ cycle(p, j, -1) ^ cycle(p, i, -1)
                    require(deletion(t, p, i, j) == direct, (mask, p, i, j))
            expected = (mask in exceptional if k == 5 else
                        sorted(map(sum, t)) == list(range(k)))
            require(test == expected, (k, mask))
            count += test
        require(count == (160 if k == 5 else 720), (k, count))
        print(k, n, count)


def samples():
    # Direct integral matrices in the chain basis. Check (1) and (5) without
    # constructing U through (4). Every model F has multiplier -1.
    rng = Random(5109)
    count = 0
    for k in range(5, 12):
        modulus = 1 << (k+2)

        def mat(d, f):
            return tuple(tuple(f(i, j) % modulus for j in range(d)) for i in range(d))

        def product(a, b):
            return tuple(tuple(sum(x*y for x, y in zip(r, c)) % modulus
                               for c in zip(*b)) for r in a)

        def chain(t):
            n = len(t)-1
            d = 2*(n//2)
            one = mat(d, lambda i, j: int(i == j))
            f = mat(d, lambda i, j: one[i][j]*(-1)**(n-i))
            star = []

            def turn(lo, hi):
                v = tuple(int(lo <= i < hi)-int(hi > d and i % 2 == 0) for i in range(d))
                w = tuple((v[j-1] if j else 0)-(v[j+1] if j+1 < d else 0) for j in range(d))
                pos, neg = (mat(d, lambda i, j: one[i][j]+sgn*2*v[i]*w[j])
                            for sgn in (1, -1))
                return pos, neg, v, w

            for i in range(n):
                star.append(turn(i, n))
                for j in range(i+1, n+1):
                    if t[i][j]:
                        f = product(turn(i, j)[0], f)
            a = mat(d, lambda i, j: (f[i][j]-one[i][j])//2)
            aa = product(a, a)
            u = [[sum(w[h]*aa[h][l]*v[l] for h in range(d) for l in range(d)) % 2
                  for _, _, v, _ in star] for _, _, _, w in star]
            order = rng.sample(range(n), n)
            h, hinv = star[order[0]][:2]
            for c, b in enumerate(order[1:], 2):
                x, y = star[b][:2]
                h, hinv = (product(product(h, x), product(hinv, y)),
                           product(product(x, h), product(y, hinv)))
                if c < 3:
                    continue
                m = product(h, f)
                change = sum(m[i][i]-f[i][i] for i in range(d)) % (1 << (c+3))
                bit = (c == 3) ^ u[b][order[0]] ^ u[b][order[1]]
                require(change == bit << (c+2), (k, order, c, change, bit))
            return u

        for _ in range(15):
            t = orientation(k, rng.getrandbits(k*(k-1)//2))
            u = chain(t)
            p = rng.randrange(k-1)
            keep = [i for i in range(k) if i != p]
            w = chain([[t[i][j] for j in keep] for i in keep])
            for i, j in combinations(range(k-2), 2):
                x, y = keep[i], keep[j]
                require(w[i][j] ^ u[x][y] == deletion(t, p, x, y), (k, p, x, y))
                count += 1
    print("direct comparisons", count)


if __name__ == "__main__":
    census()
    samples()
