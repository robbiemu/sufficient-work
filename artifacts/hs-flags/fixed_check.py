"""Finite graph and coefficient tests for fixed.md. Use python3 -B.

The mixer is tested separately from the decoder. Its tiny inner graph
illustrates the heavy-bucket count without an asymptotic compression rate.
The decoder uses the two explicit polynomial graphs in lift_check.py.
"""

from collections import Counter
from itertools import combinations, product
from fractions import Fraction as F
from functools import cache

from lift_check import graph


def visit_test():
    # F4 in the basis 1,x with x^2=x+1. Nonzero elements are 1,x,x^2.
    def mul(a, b):
        return 0 if not a or not b else 1 + (a+b-2) % 3

    q, u = 4, 3
    parts, size = range(q), 1 << u

    def shift(j, a, b):
        bits, v = 0, mul(j, b)
        for i in range(u):
            bits |= (v & 1) << i
            v = mul(v, a)
        return bits

    # For every two distinct groups check all nonconstant Walsh biases.
    shifts = [[shift(j, a, b) for a, b in product(parts, repeat=2)] for j in parts]
    biases = []
    for i, j in combinations(parts, 2):
        for r in range(1, size):
            biases.append(abs(sum((-1)**((r & (x ^ y)).bit_count())
                                  for x, y in zip(shifts[i], shifts[j], strict=True))))
    assert max(biases) <= u*q

    # Inner graph on the 16 preimages: three evaluations of a line.
    # Loss <=1/6 up to size 2 from one shared evaluation.
    buckets, outputs = [], []
    for x, a, b in product(range(size), parts, parts):
        ids = [j*size + (x ^ shift(j, a, b)) for j in parts]
        buckets.append(ids)
        outputs.append(sum(1 << (12*t+4*r+(mul(r, a)^b))
                           for t in ids for r in range(3)))
    assert set(Counter(t for ids in buckets for t in ids).values()) == {q*q}
    assert all(row.bit_count() == 12 for row in outputs)
    heavy, worst, ntriples = 0, 0, 0
    # Every left triple, with K=2. At a given part only a triple
    # entirely in one bucket contributes heavy visits.
    for i, j, k in combinations(range(len(outputs)), 3):
        visits = sum(x == y == z for x, y, z in
                     zip(buckets[i], buckets[j], buckets[k], strict=True))
        distinct = (outputs[i] | outputs[j] | outputs[k]).bit_count()
        assert distinct*6 >= 5*9*(q-visits)
        heavy += visits > 0
        worst = max(worst, visits)
        ntriples += 1
    print("max bias numerator, triples, heavy triples, worst parts",
          max(biases), ntriples, heavy, worst)
    assert heavy and worst == q  # beta=0 and equal x hit all the same buckets.


def synth(graphs, coefficients):
    value = coefficients[-1]
    for rows, v in reversed(list(zip(graphs, coefficients[:-1], strict=True))):
        value = [a+(16//len(row))*sum(value[j] for j in row)
                 for a, row in zip(v, rows, strict=True)]
    return value


def integer_walsh(x):
    x = x.copy()
    s = 1
    while s < len(x):
        for i in range(len(x)):
            if not (i & s):
                x[i], x[i+s] = x[i]+x[i+s], x[i]-x[i+s]
        s *= 2
    return x


def decode_trace(raw_sums, graphs, corrupt):
    # Exact dyadic coefficients in units 1/n with n=512. T=1, L=16,
    # tau=1/64, levels 512 -> 256 -> 64. Use signed anchors of magnitude 1.
    n, sizes = 512, [512, 256, 64]
    grid = sorted(range(-n, n+1, n//64), key=lambda z: (abs(z), z))

    @cache
    def decision(a, sign, copies, flip):
        assert sign in (-1, 1) and abs(a) <= n
        # Force set throughout the gray band. Flip one flag at zero.
        for lam in grid:
            sets = copies * (abs(a-lam*sign) > 2*n//64)
            if lam == 0 and flip:
                assert sets == copies and abs(a) >= 4*n//64
                sets -= 1
            if 2*sets <= copies:
                return lam
        raise AssertionError("a clear grid point exists")

    # Center in numerator units with denominator 2**i after i iterations.
    # Truth is fixed. Coefficients are latent and used only to form the
    # replies and check the next promise. The decoder uses only guesses.
    latent = [list(map(F, raw_sums)), [F(0)]*256, [F(0)]*64]
    center = [0]*n
    step, flips, worst = 0, 0, 0
    while (1 << step) <= 4*n*(1+16+256):
        sign = (-1)**step
        assert max(abs(a) for v in latent for a in v) <= n
        assert synth(graphs, latent) == [(y << step)-c
                                         for y, c in zip(raw_sums, center, strict=True)]
        attack = {}
        if corrupt:
            for j in (step % 2, 1-step % 2):
                pos = max(range(sizes[j]), key=lambda i: abs(latent[j][i]))
                if abs(latent[j][pos]) >= 4*n//64:
                    attack[j] = pos
                    break
        guesses = [[decision(a*sign, sign, n//sizes[j], attack.get(j) == i)
                    for i, a in enumerate(v)] for j, v in enumerate(latent)]
        flips += len(attack)
        center = [2*(c+b) for c, b in zip(center, synth(graphs, guesses), strict=True)]

        # Demonstrate an admissible next representation, never returned.
        nxt, carry = [], [F(0)]*n
        for j, (v, g) in enumerate(zip(latent, guesses, strict=True)):
            delta = [a-b for a, b in zip(v, g, strict=True)]
            if j in attack:
                p, rows = attack[j], graphs[j]
                assert g[p] == 0
                w = [delta[p] if i in rows[p] else F(0) for i in range(sizes[j+1])]
                delta = [a-sum(w[i] for i in row)/len(row)
                         for row, a in zip(rows, delta, strict=True)]
            else:
                w = [F(0)]*(sizes[j+1] if j+1 < len(sizes) else 0)
            nxt.append([2*(a+b/16) for a, b in zip(delta, carry, strict=True)])
            carry = w
        latent = nxt
        step += 1
        worst = max(worst, max(abs((y << step)-c) for y, c in
                               zip(raw_sums, center, strict=True)))
    assert synth(graphs, latent) == [(y << step)-c
                                     for y, c in zip(raw_sums, center, strict=True)]
    assert max(abs(a) for v in latent for a in v) <= n
    assert [round(F(c, 1 << step)) for c in center] == raw_sums
    return step, flips, worst/n


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    visit_test()
    graphs = graph(512, 16, 0b10011), graph(256, 8, 0b1011)
    for signs in ([1]*512, [1 if i*i % 47 < 20 else -1 for i in range(512)]):
        sums = integer_walsh(signs)
        assert sum(y*y for y in sums) == 512**2
        for corrupt in (False, True):
            steps, flips, worst = decode_trace(sums, graphs, corrupt)
            assert bool(flips) == corrupt
            print("peak sum, steps, flips, worst post-update normalized residual",
                  max(map(abs, sums)), steps, flips, worst)
