"""Run python3 -B artifacts/hs-transcripts/saturated_check.py.

Exact small checks of saturated.md. Here M=r=8, below the asymptotic
regime. The robust peak calculation is for the diagonal transcript alone.
"""

from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations, product
from operator import xor


h, r, M, B = 4, 8, 8, 4
n, d = M*B, r*M*B
GOOD, BAD = (0, 1, 2, 3), (0, 1, 2, 4)


def chi(i, j):
    return (-1)**((i & j).bit_count() % 2)


def dot(row, vector):
    return sum(a*b for a, b in zip(row, vector))


def dependence(S):
    return any(reduce(xor, subset) == 0 for size in (2, 4, 6)
               for subset in combinations(S, size))


def robust():
    assert dependence(GOOD) and not dependence(BAD)
    supported = 0
    for f in product((-1, 1), repeat=M):
        a = [Fraction(sum(f[t]*chi(i, t) for t in range(M)), M)
             for i in range(M)]
        assert sum(x*x for x in a) == 1
        inside = max(abs(a[i]) for i in BAD)
        outside = max(abs(x) for i, x in enumerate(a) if i not in BAD)
        e = 1 - sum(a[i]**2 for i in BAD)
        assert e >= ((1-inside)/16)**2
        assert e >= (1-inside)/4096
        if e == 0:
            supported += 1
            assert inside == 1

        # Treat f as the modal sign on each t. Changing j positions can
        # cost 2j/n in each low coefficient. An unused high character can
        # instead attain 2j/n by the slice check below. For each p, choose
        # the largest diagonal k and align every other group's contribution
        # at (p,k,0). Averaging these r bounds gives the average over groups
        # of diagonal + (r-1)*free, even for different masks on each group.
        for j in range(n//2+1):
            loss = Fraction(2*j, n)
            diagonal = max(0, inside-loss)
            free = max(loss, outside-loss)
            assert diagonal + (r-1)*free >= 1
    assert supported == 2*h
    print(f"modal signs={2**M} supported={supported} bad raw lower={n}")


def align(f, omega, fixed):
    def score(pi):
        return sum(s*chi(omega, pi[z]) for z, s in enumerate(f))

    pi = max((p for p in permutations(range(B)) if all(p[z] == z for z in fixed)),
             key=score)
    return pi, score(pi)


def slices():
    cases = 0
    for f in product((-1, 1), repeat=B):
        minority = min(f.count(1), f.count(-1))
        for omega, marks in product(range(1, B), range(1 << B)):
            fixed = [z for z in range(B) if marks >> z & 1]
            _, score = align(f, omega, fixed)
            assert score >= 2*minority - 4*len(fixed)
            if not fixed:
                assert score == 2*minority
            cases += 1
    # One mark can cost four, even when the character was a perfect match.
    assert align((-1, 1, -1, 1), 1, [0])[1] == 0
    print(f"slice cases={cases} sharp one-mark loss=4")


def table(S, target=(0, 1), sign=1, reorder=False):
    rows = [[] for _ in range(d)]
    for y in range(r):
        assigned = {(y, k): (i, 0) for k, i in enumerate(S)}
        assigned[y ^ 1, 1] = (1, 1)  # touched slot
        if y:
            assigned[0, 0] = target
        unused = iter(sorted(set(product(range(M), range(B))) - set(assigned.values())))
        order = [align((-1, 1, -1, 1), 1, [0] if t % 2 == 0 else [])[0]
                 if reorder else range(B) for t in range(M)]
        for p, k in product(range(r), range(h)):
            nu, omega = assigned[p, k] if (p, k) in assigned else next(unused)
            eps = sign if y and (p, k) == (0, 0) else 1
            block = [eps*chi(nu, t)*chi(omega, z) for t in range(M) for z in order[t]]
            for b in range(r):
                rows[p*n+k*r+b].extend(chi(b, y)*v for v in block)
    # Hamming distance checks all distinct row products.
    assert all(len(row) == d and set(row) <= {-1, 1} for row in rows)
    bits = [sum((x < 0) << j for j, x in enumerate(row)) for row in rows]
    assert all((u ^ v).bit_count() == d//2 for u, v in combinations(bits, 2))
    return rows


def transcript(A):
    diagonal, touched = [], []
    for y in range(r):
        block = [row[y*n:(y+1)*n] for row in A[y*n:(y+1)*n]]
        for i, j in product(range(n), repeat=2):
            expected = n*chi(i % r, y)*chi(j % r, y) if i//r == j//r else 0
            assert dot(block[i], block[j]) == expected
        diagonal.extend(block)
        touched.extend(A[(y ^ 1)*n+r][y*n+t*B] for t in range(0, M, 2))
    return diagonal, touched


def completions():
    good = table(GOOD)
    bent = [(-1 if t % 4 == 3 else 1) for t in range(M) for _ in range(B)]*r
    assert all(dot(row, bent)**2 == d for row in good)
    bad = table(BAD)
    replies = transcript(bad)
    assert transcript(good)[0] != replies[0]
    assert max(abs(sum(row)) for row in bad) == n
    # Make the low and high alternatives in (5) concrete. In both cases
    # row zero varies while every touched reply and diagonal stays fixed.
    low = [chi(3, t) for t in range(M) for _ in range(B)]*r
    high = [-chi(1, z) for z in range(B)]*(r*M)
    for target, mask, size in [((3, 0), low, n), ((0, 1), high, n//2)]:
        for sign in (1, -1):
            A = table(BAD, target, sign, mask == high)
            assert transcript(A) == replies
            assert dot(A[0], mask) == sign*(r-1)*size
    print(f"d={d} good raw peak=16 bad raw upper={n} touched={len(replies[1])}")


if __name__ == "__main__":
    slices()
    robust()
    completions()
