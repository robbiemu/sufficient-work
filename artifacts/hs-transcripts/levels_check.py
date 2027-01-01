"""Run python3 -B artifacts/hs-transcripts/levels_check.py.

Exact finite checks of two-level product recovery, replacement of close
relations and a padded direct sum. No selector or probe bound is tested.
"""

from itertools import product
from math import gcd
from random import Random


def dot(row, v):
    return sum(x*y for x, y in zip(row, v))


def recover(v, a, b, ask):
    """ask(S) returns signs and the product with level b on S, a elsewhere."""
    t, U = len(v), max(map(abs, v))
    q, inv = (b, pow(a, -1, b)) if a else (2, 1)
    indices = set(range(t))
    residual, result = list(v), [0]*t
    scale = 1
    while scale <= 2*t*U:
        # Fix all bit supports before subtracting any of the signed vectors.
        residues = [x % q for x in residual]
        for bit in range((q-1).bit_length()):
            active = {j for j in indices if residues[j] & (1 << bit)}
            weight = inv << bit
            while active:
                high = indices - active if a else active
                signs, z = ask(high)
                direction = 1 if sum(signs[j] for j in active) >= 0 else -1
                c = direction*weight
                for j in indices:
                    residual[j] -= c*signs[j]*(b if j in high else a)
                    result[j] += scale*c*z[j]
                missed = {j for j in active if signs[j] != direction}
                assert 2*len(missed) <= len(active)
                active, weight = missed, 2*weight
        assert all(x % q == 0 for x in residual)
        residual = [x//q for x in residual]
        scale *= q
    return [(x+t*U) % scale - t*U for x in result]


def check_products():
    rng = Random(17)
    count = 0
    for t in (1, 2, 4, 8):
        A = [[(-1)**((i & j).bit_count() + j) for j in range(t)] for i in range(t)]
        vectors = list(product((-1, 0, 1), repeat=t)) if t <= 4 else []
        vectors += [row for row in A[:2]]  # attain tU on one output
        vectors += [[rng.randint(-999, 999) for _ in range(t)] for _ in range(3)]
        pairs = [(a, b) for b in range(1, 2*t+2) for a in range(b) if gcd(a, b) == 1]
        for (a, b), mode, v in product(pairs, ("negative", "split", "random"), vectors):
            def ask(high):
                signs = [-1]*t
                if mode == "split":  # force the maximum number of halvings
                    active = set(range(t)) - high if a else high
                    for j in sorted(active)[::2]:
                        signs[j] = 1
                if mode == "random":
                    signs = [rng.choice((-1, 1)) for _ in range(t)]
                w = [s*(b if j in high else a) for j, s in enumerate(signs)]
                return signs, [dot(row, w) for row in A]

            assert recover(v, a, b, ask) == [dot(row, v) for row in A]
            count += 1
    print(f"integer products={count} seed=17")


def check_relations():
    count = empty = boundary = 0
    for t in range(1, 9):
        # xi=1. Store both rational centers in units of 1/(8t).
        box = range(-2*t, 2*t+1)
        for a, gap in product(range(32*t+1), (8*t, 8*t+1, 16*t, 16*t+1)):
            b = a + gap
            near = [(k, l) for k, l in product(box, repeat=2)
                    if (k or l) and abs(k*a + l*b) <= 1]
            if near:
                k, l = near[0]
                g = gcd(k, l)
                u, v = abs(l)//g, abs(k)//g
                assert all(k*y == l*x for x, y in near)
                boundary += any(abs(x*a + y*b) == 1 for x, y in near)
            else:
                u, v = 0, 1
                empty += 1
            assert 0 <= u < v <= 2*t and gcd(u, v) == 1
            assert all(x*u + y*v == 0 for x, y in near)
            count += 1
    assert empty and boundary
    print(f"center pairs={count} no relation={empty} threshold equality={boundary}")


def check_padding():
    # Two independent private blocks, each W_2 or its row swap.
    W = ((1, 1), (1, -1))
    choices = (W, W[::-1])
    tables = []
    for blocks in product(choices, repeat=2):
        M = [[W[r][i]*(blocks[i][y][j] if not p else W[h][p]*W[y][j])
              for i, p, j in product(range(2), repeat=3)]
             for r, h, y in product(range(2), repeat=3)]
        assert all(dot(x, y) == 8*(i == j)
                   for i, x in enumerate(M) for j, y in enumerate(M))
        tables.append(M)

    def width(values):
        return max(values) - min(values)

    count = 0
    for levels in product((1, 3), repeat=2):
        padded = (levels + tuple(4-x for x in levels))*2
        assert padded.count(3) == 4
        for signs in product((-1, 1), repeat=8):
            v = [x*s for x, s in zip(padded, signs)]
            for y in range(2):
                full = width([dot(M[y], v) for M in tables])
                private = sum(width([dot(A[y], v[i:i+2]) for A in choices])
                              for i in (0, 4))
                assert full == private
                count += 1
    print(f"padded row ranges={count} completions={len(tables)}")


if __name__ == "__main__":
    check_products()
    check_relations()
    check_padding()
