"""Run python3 -B artifacts/hs-transcripts/matched_check.py.

Finite checks of matched.md. Build dense tables by executing the stages.
The two decoders see only separate fixed lists of scalar replies. Exhaustive
sign choice here checks the flat certificate, not the charged rounding time.
"""

from collections import Counter
from itertools import permutations, product
from random import Random


def chi(x, y):
    return (-1)**((x & y).bit_count() % 2)


# A signed permutation stores the signed one-based image of each basis vector.
def sign(a):
    return 1 if a > 0 else -1


def compose(g, f):
    return tuple(sign(a)*g[abs(a)-1] for a in f)


def inverse(g):
    f = [0]*len(g)
    for i, a in enumerate(g, 1):
        f[abs(a)-1] = sign(a)*i
    return tuple(f)


def table(layers, h):
    d = len(layers[0])*h
    rows = [tuple(int(j == k) for k in range(d)) for j in range(d)]
    for i in range(d.bit_length()-1):
        if i < len(layers):
            rows = [tuple(sign(a)*x for x in rows[n*h+abs(a)-1])
                    for n, g in enumerate(layers[i]) for a in inverse(g)]
        bit = d >> (i+1)
        rows = [tuple(x + (-y if k & bit else y)
                      for x, y in zip(rows[k & ~bit], rows[k | bit]))
                for k in range(d)]
    return tuple(rows)


def normalize(layers):
    maps = [list(layer) for layer in layers]
    for i in range(len(maps)-1):
        bit = len(maps[i]) >> (i+1)
        for n, g in enumerate(maps[i]):
            if n & bit:
                continue
            for k in (n, n | bit):
                maps[i][k] = compose(inverse(g), maps[i][k])
                maps[i+1][k] = compose(maps[i+1][k], g)
    return maps


def batch(A, tiles, h):
    basis = [1 << i for i in range(h.bit_length()-1)]
    queries = [(v*h+b, u*h+a) for v, u in tiles for b in [0]+basis for a in range(h)]
    replies = {(i, j): A[i][j] for i, j in queries}
    assert len(replies) == len(tiles)*h*h.bit_length()

    def image(i, j):
        s = replies[i, j]
        return s*(1 + sum(b for b in basis if replies[i+b, j] != s))

    return {(v, u): tuple(image(v*h, u*h+a) for a in range(h)) for v, u in tiles}


def recover(A, D, h):
    R = 1 << D
    plan = {}
    for i in range(D):
        suffix = (R >> i)-1
        for n in range(R):
            if i == D-1 or n & (R >> (i+1)):
                plan[i, n] = n & ~suffix, n & suffix
    assert len(plan) == (D+1)*R//2
    tiles = batch(A, plan.values(), h)
    maps = [[tuple(range(1, h+1))]*R for _ in range(D)]
    for (i, n), (v, u) in reversed(plan.items()):
        g = tuple(chi(u, v)*a for a in tiles[v, u])
        for j in range(D-1, i, -1):
            suffix = (R >> j)-1
            g = compose(inverse(maps[j][(v & ~suffix) | (u & suffix)]), g)
        maps[i][n] = g
    return maps


def tile_row(g, b):
    return tuple(sign(a)*chi(b, abs(a)-1) for a in g)


def dot(row, vector):
    return sum(a*b for a, b in zip(row, vector))


def flat(cross, r, h):
    mask, output = [0]*(r*r*h), []
    for y in range(r):
        first = [cross[y*r, x*r+y] for x in range(r)]
        tests = [tile_row(compose(cross[y*r+q, y], inverse(first[0])), b)
                 for q in range(r) for b in range(h)]
        z = min(product((1, -1), repeat=h),
                key=lambda z: max(abs(dot(row, z)) for row in tests))
        output.extend(r*dot(row, z) for row in tests)
        for x, g in enumerate(first):
            j = (x*r+y)*h
            mask[j:j+h] = [sign(a)*z[abs(a)-1] for a in g]
    return mask, tuple(output)


def check(layers, h):
    D, r = len(layers), 1 << (len(layers)//2)
    A = table(layers, h)
    canonical = normalize(layers)
    assert table(canonical, h) == A
    assert recover(A, D, h) == canonical
    tiles = [(y*r+q, x*r+y) for y, q, x in product(range(r), repeat=3)
             if q == 0 or x == 0]
    assert len(tiles) == r*(2*r-1)
    cross = batch(A, tiles, h)
    mask, output = flat(cross, r, h)
    assert set(mask) <= {-1, 1}
    assert max(map(abs, output))**2 <= len(A)*((4*len(A)).bit_length()-1)  # 2 ln 2 > 1
    for y in range(r):
        for q, x in product(range(r), repeat=2):
            v, u = y*r+q, x*r+y
            g = compose(cross[v, y], compose(inverse(cross[y*r, y]), cross[y*r, u]))
            for b in range(h):
                assert A[v*h+b][u*h:(u+1)*h] == tile_row(g, b)
        group = [a if j//h % r == y else 0 for j, a in enumerate(mask)]
        response = [dot(row, group) for row in A]
        assert sum(a*a for a in response) == r**3*h**2
        assert response == [a if i//(r*h) == y else 0 for i, a in enumerate(output)]
    return A, tuple(cross.values()), mask, output


def counts():
    tables = Counter()
    for maps in product(((1,), (-1,)), repeat=8):
        A, _, _, _ = check([maps[:4], maps[4:]], 1)
        tables[A] += 1
    assert len(tables) == 64 and set(tables.values()) == {4}
    print("D=2 h=1 assignments=256 tables=64 multiplicity=4")


def completions():
    # The worked swap example. Vary both off-diagonal midpoint maps.
    identity = (1, 2)
    group = [tuple(i*s for i, s in zip(p, signs)) for p in permutations(identity)
             for signs in product((1, -1), repeat=2)]
    tables, transcripts, flat_outputs, weighted = set(), set(), set(), set()
    for left, right in product(group, repeat=2):
        A, cross, mask, output = check([[identity, identity, (2, 1), identity],
                                        [identity, left, right, identity]], 2)
        tables.add(A)
        transcripts.add(cross)
        flat_outputs.add(output)
        assert output[:4] == (4, 0, 4, 0)
        # Double the x=1 half. Group y=0 now leaks energy into p=1.
        z = [a*(1+j//4) for j, a in enumerate(mask)]
        leak = [dot(row, [a if j//2 % 2 == 0 else 0 for j, a in enumerate(z)])
                for row in A[4:]]
        assert sum(a*a for a in leak) == 8
        weighted.add(tuple(dot(row, z) for row in A))
    assert len(tables) == 64 and len(transcripts) == len(flat_outputs) == 1
    assert len(weighted) == 16
    print(f"D=2 h=2 cross=1 tables=64 flat=1 weighted={len(weighted)} leakage=8")


def flat_boundary():
    # The guarantee is not peak <= 2 sqrt(d), even for the minimizing z.
    rng = Random(0)
    layers = [[tuple(a*rng.choice((-1, 1)) for a in rng.sample(range(1, 9), 8))
               for _ in range(16)] for _ in range(4)]
    A, _, _, output = check(layers, 8)
    peak = max(map(abs, output))
    assert peak == 24 and peak**2 > 4*len(A)
    print("D=4 h=8 d=128 flat peak=24 beyond 2 sqrt(d)")


def weighted_failure():
    rng = Random(117)
    layers = [[tuple(a*rng.choice((-1, 1)) for a in rng.sample(range(1, 5), 4))
               for _ in range(16)] for _ in range(4)]
    A, _, mask, output = check(layers, 4)
    assert max(map(abs, output)) == 16
    # Freeze eight u groups chosen for large signed contributions to row zero.
    # This defeats this flat mask only. It is not a selector lower bound.
    half = {0, 1, 4, 8, 9, 11, 12, 14}
    z = [a*(3 if j//4 in half else 1) for j, a in enumerate(mask)]
    assert dot(A[0], z) == 64 and dot(z, z) == 320
    assert 64**2 > 12*320  # 2 ln(4d) = 16 ln 2 < 12
    print("D=4 h=4 d=64 flat peak=16 weighted row zero=64 norm squared=320")


if __name__ == "__main__":
    counts()
    completions()
    flat_boundary()
    weighted_failure()
