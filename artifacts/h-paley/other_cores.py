"""Concrete cyclic words and forced column permutations for other-cores.md."""
from collections import Counter
from functools import reduce
from operator import xor

from rigidity import check


def mul(x, y):
    """Product in F_2[w] modulo w^3+w+1."""
    v = 0
    while y:
        if y & 1:
            v ^= x
        x = (x << 1) ^ (11 if x & 4 else 0)
        y >>= 1
    return v


def cube(x):
    return mul(x, mul(x, x))


def swap(x):
    return (x & 1) | ((x & 2) << 1) | ((x & 4) >> 1)


def negative(x):
    return cube(x) & 1


E = range(8)
THETA = [next(y for y in E if cube(y) == swap(cube(x))) for x in E]


def tau(x):
    return (THETA[x[0]],)+x[1:]


def replay(poly, generator):
    """Coefficients are in ascending order, omitting the leading one."""
    b = len(poly)
    q = 8**b-1

    def product(x, y):
        out = [0]*(2*b-1)
        for i, s in enumerate(x):
            for j, t in enumerate(y):
                out[i+j] ^= mul(s, t)
        for k in range(2*b-2, b-1, -1):
            for j, t in enumerate(poly):
                out[k-b+j] ^= mul(out[k], t)
        return tuple(out[:b])

    one = (1,)+(0,)*(b-1)
    x = one
    columns = []
    for _ in range(q):
        columns.append(x)
        x = product(x, generator)
    check(x == one and len(set(columns)) == q and all(map(any, columns)), "generator")
    basis = [tuple(int(i == j) for j in range(b)) for i in range(b)]
    rows = [tuple(product(columns[-i], e)[0] for e in basis) for i in range(q)]
    check(set(rows) == set(columns), "dual coordinates")
    row_id = {r: i for i, r in enumerate(rows)}
    col_id = {c: j for j, c in enumerate(columns)}
    perm = [col_id[tau(c)] for c in columns]
    word = [negative(x[0]) for x in columns]

    def mask(i, order):
        return sum(word[(j-i) % q] << k for k, j in enumerate(order))

    blocks = [mask(i, range(q)) for i in range(q)]
    check(all(s.bit_count() == (q+1)//2 for s in blocks), "weight")
    check(all((s ^ blocks[0]).bit_count() == (q+1)//2 for s in blocks[1:]), "shifts")
    for i, r in enumerate(rows):
        check(all(word[(j-i) % q] == negative(reduce(xor, (mul(a, b) for a, b in zip(r, x))))
                  for j, x in enumerate(columns)), "cyclic order")

    def on_panel(x):
        return x[0] == 0 or not any(x[1:])

    panel = [i for i, r in enumerate(rows) if on_panel(r)]
    fixed = [i for i in panel if rows[i] == tau(rows[i])]
    left = row_id[(2,)+(0,)*(b-1)]
    right = row_id[(4,)+(0,)*(b-1)]
    check(len(panel) == 8**(b-1)+6 and len(fixed) == len(panel)-4, "sizes")
    moved = [row_id[tau(r)] for r in rows]
    check(moved[left] == right, "disputed label")
    partners = {mask(i, perm): i for i in range(q)}
    check({i: partners[s] for i, s in enumerate(blocks) if s in partners} ==
          {i: moved[i] for i in panel}, "no partner off panel")
    check(all(word[(j-i) % q] == word[(perm[j]-moved[i]) % q]
              for j, c in enumerate(columns) if on_panel(c) for i in range(q)), "column panel")

    def histogram(indices):
        return Counter(tuple(word[(j-i) % q] for i in indices) for j in range(q))

    actual = histogram(fixed+[left])
    check(len(actual) == q and actual == histogram(fixed+[right]), "forced matching")
    if b == 2:
        check([i for i in panel if i < moved[i]] == [9, 45], "moved rows")
        check((moved[9], moved[45], moved[42], perm[48]) == (36, 54, 42, 14), "indices")
        check((word[48-42], word[14-42]) == (0, 1), "failing sign")
    print("core", q, "panel", len(panel), "fixed", len(fixed), "no partners", q-len(panel))


if __name__ == "__main__":
    replay((1, 1), (1, 2))
    replay((1, 0, 2), (0, 0, 2))
