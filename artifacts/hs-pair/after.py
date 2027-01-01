"""Exact finite replay. Run python3 -B artifacts/hs-pair/after.py."""

from collections import Counter
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def operators(n):
    slots = list(product(range(2), range(n)))
    # P_a sends e_j to e_{j+a mod n}. R_a = [P_a, (-1)^a P_a].
    P = [[[int(k == (j+a) % n) for j in range(n)] for k in range(n)] for a in (0, 1)]
    R = [[row + [(-1)**a * x for x in row] for row in P[a]] for a in (0, 1)]
    for (a, k), (b, l) in product(slots, repeat=2):
        assert dot(R[a][k], R[b][l]) == 2 * ((a, k) == (b, l))

    # Check M(E_pk)e_t in every slot. By bilinearity the two blocks of
    # V(s) vec(F) are F R_a s for every F and s. Thus L(s) = [u I, v I]/4
    # gives Fz, and each output's coefficients on its own F row span only
    # R_0 s and R_1 s even if L(s) can mix all physical rows.
    for t, (v, j) in enumerate(slots):
        for p in range(n):
            labels = set()
            for k in range(n):
                for a, i in slots:
                    cell = (-1)**(a*v) * ((i, (j+a) % n) == (p, k))
                    assert cell == (i == p) * R[a][k][t]
                    if cell:
                        labels.add(k)
            assert len(labels) == 2
    return R


def replay(n, expected):
    R = operators(n)
    target = (1,)*(n//2) + (0,)*(n//2)
    deficient = adaptive = 0
    hits = Counter()
    for s in product((-1, 1), repeat=2*n):
        x, y = (tuple(dot(row, s)//2 for row in block) for block in R)
        assert dot(x, x) + dot(y, y) == n
        rank_one = dot(x, y)**2 == dot(x, x)*dot(y, y)
        deficient += rank_one

        # For integral z in the real span, write 2z = ux + vy with integer
        # u,v. A nonsingular minor of the ternary pair has determinant
        # ±1 or ±2. At rank one use a single nonzero vector with a unit entry.
        # Reducing u,v modulo four preserves integrality and parity of z.
        choices = [(u, v) for u, v in product(range(4), repeat=2)
                   if all((u*a + v*b) % 4 == 2*t for a, b, t in zip(x, y, target))]
        assert not (rank_one and choices)
        adaptive += bool(choices)
        hits.update(choices)

    assert hits == {(2, 0): 2**n, (0, 2): 2**n, (2, 2): 2**(n+1)}
    # A fixed successful pair cannot survive every single-sign flip.
    # Each flip changes z by a signed column of (u R_0 + v R_1)/2.
    for u, v in hits:
        assert any((u*a + v*b) % 4 for X, Y in zip(*R) for a, b in zip(X, Y))
    fixed = hits[2, 0]  # z = x
    assert (deficient, adaptive, fixed) == expected
    print("n", n, "words", 4**n, "rank one", deficient, "adaptive", adaptive, "fixed", fixed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    replay(4, (48, 64, 16))
    replay(8, (576, 1024, 256))
