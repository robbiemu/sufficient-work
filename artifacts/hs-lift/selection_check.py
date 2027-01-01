"""Finite selection.md example. Run with Python 3.10+.

d=64, K=L=4. Use raw row peak 47/32, gamma=1/512 and reduced grids.
Check every group signing. The unhalved flags use exact linear signals,
v=1 and a bound for seven arbitrary errors. A control restricts v to
z=0. No compiler, sharp HS threshold, general witness or asymptotic claim.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


D = range(64)
LABELS = range(4)
TIMES = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))


def word(bits):
    # Bit j set means a minus sign at column j. Products become XOR.
    return sum(1 << j for j, bit in enumerate(bits) if bit)


def phase(r, j):
    return (r & j).bit_count() % 2


def perm(j):
    # j = x + 4*y + 16*z, field basis 1, a with a^2 = a+1.
    return j ^ TIMES[j//16][j//4 % 4]


def bent(j):
    return phase(j//16, j % 4) ^ (j//4 % 4 == 3)


def raw(w, n=64):
    return n - 2*(w & ((1 << n)-1)).bit_count()


DELTA = word(j % 16 == 4 for j in D)
A = [word(phase(i, j) for j in D) for i in D]
B = [DELTA ^ word(phase(i, perm(j)) for j in D) for i in D]
OMEGAS = [word((w >> (j//16)) & 1 for j in D) for w in range(16)]
MASKS = (word(bent(j) for j in D), DELTA ^ word(bent(perm(j)) for j in D))


def reads():
    quartet = 15 << (16*2 + 4)  # z=2, y=1, all x
    for kind, table in enumerate((A, B)):
        assert {phase(r ^ w, quartet) for r, w in product(table, OMEGAS)} == {kind}
        columns = [word((r >> j) & 1 for r in table) for j in D]
        for a, b, c in combinations(columns, 3):
            u, v = a ^ b, a ^ c
            assert (u.bit_count(), v.bit_count(), (u & v).bit_count()) == (32, 32, 16)
        # Each relative pattern has 16 row labels. Group signs only
        # relabel patterns. A row reversal fixes the first answer, and
        # at most two labels are already taken by other physical rows.
    print("Labels per relative triple pattern, four-read products", 16, (1, -1))


def masks():
    mixed = (MASKS[0] & 0xffffffff) | (MASKS[1] & ~0xffffffff)
    for kind, table in enumerate((A, B)):
        def peak(s):
            return max(abs(raw(r ^ w ^ s)) for r, w in product(table, OMEGAS))

        # F just changes omega. The mixed mask works on E,F at 3/2.
        assert A[16] in OMEGAS
        assert (peak(MASKS[kind]), peak(MASKS[1-kind]), peak(mixed)) == (8, 16, 12)

    # Any common E peak <= 47/32 forces each sum of four absolute
    # inner dots <= 10 by aligning omega (even integers, 8*47/32 < 12).
    # At fixed z the shear merely permutes the inner Walsh rows.
    inner = [r & 65535 for r in A[:16]]
    twisted = [r ^ 16 for r in inner]
    for table, rows in ((A, inner), (B, twisted)):
        for z in LABELS:
            assert sorted((r >> (16*z)) & 65535 for r in table[:16]) == sorted(rows)
    best = 512
    for s in range(1 << 15):  # Last sign fixed by global reversal in this group.
        dots = [abs(16 - 2*(r ^ s).bit_count()) for r in inner + twisted]
        if max(dots) <= 10:
            best = min(best, sum(dots))
    assert best == 84 and 4*best > 2*16*10

    # Each selected mask covers the entire normalized bank below.
    # Carrier norm >= 1, raw peak <= sqrt(2) times its norm.
    # Perturbation norm <= 2*gamma, raw peak <= 8*2*gamma.
    gamma = Fraction(1, 512)
    assert Fraction(10, 7)**2 >= 2
    assert (Fraction(10, 7)+16*gamma)/(1-2*gamma) <= Fraction(47, 32)
    print("Common E lower and upper totals under cap 10", 4*best, 2*16*10)
    print("Selected and mixed worst E,F peaks", 1, Fraction(12, 8))


# Carrier parameters -1,0,1. Pair grid 0 and both signs of 1/k.
UNIT = 210
GRID = sorted({0} | {s*UNIT//k for k in (1, 2, 3, 5, 7) for s in (-1, 1)})


def decode(clear, tests):
    for r in LABELS:
        out = [UNIT]*4
        for l in LABELS:
            if l == r:
                continue
            offers = (abs(k) for k, bits in tests[l, r]
                      if any(a and b for a, b in zip(clear, bits)))
            out[l] = next(offers, None)
            if out[l] is None:
                break
        else:
            return tuple(out)
    return (0,)*4


def flags(row, shift, n=64):
    # v is one on the first n sites and zero elsewhere.
    e, f = raw(row, n), raw(row ^ A[16], n)
    bases = [a+x*b for a, b in ((e, f), (f, e)) for x in (-1, 0, 1)]
    y = [raw(row ^ shift ^ s, n) for s in B[:4]]  # Four public signings.
    # b=1/8. Undo the factor 1/64 and the input norm (<=2).
    # At tau=2^-26 every nonzero signal forces a set flag.
    assert 2*64*2*512*UNIT < 2**26
    clear = [c == 0 for c in bases]
    tests = {(l, r): [(k, [UNIT*(512*c+y[l])+k*y[r] == 0 for c in bases])
                      for k in GRID] for l, r in product(LABELS, repeat=2) if l != r}
    return clear, tests, y


def ratios(row, shift, n):
    clear, tests, y = flags(row, shift, n)
    out = decode(clear, tests)
    m = max(map(abs, y))
    if m:
        assert all(m*q == UNIT*abs(a) for q, a in zip(out, y))
    else:
        assert out == (UNIT,)*4  # First offer is -1, even for zero pairs.
    return out


def unordered():
    # Width < 1/UNIT makes every offset preserve equality exactly.
    # Counter intersection counts matches after sorting with multiplicity.
    for table, expected in ((A, {64: 16}), (B, {4: 8, 16: 8})):
        scores = []
        for w in OMEGAS:
            left, right = [Counter(ratios(r ^ w, shift, 64) for r in table)
                           for shift in (0, A[1])]
            scores.append(sum((left & right).values()))
        assert Counter(scores) == expected
        print("Multiset matches over 16 group signings", sorted(Counter(scores).items()))
    # Even a shared carrier flip changes at most one list per side.
    # Setting the unique clear carrier at row zero erases both lists.
    for shift in (0, A[1]):
        clear, tests, _ = flags(A[0], shift)
        assert clear.count(True) == 1 and any(decode(clear, tests))
        clear[clear.index(True)] = False
        assert decode(clear, tests) == (0,)*4
    assert 16 + 2*7 < 32 <= 64 - 2*7
    print("With seven errors, type zero >= 50 and type one <= 30")

    # On z=0 the shear disappears. Even B now matches perfectly.
    left, right = [Counter(ratios(r, shift, 16) for r in B) for shift in (0, A[1])]
    assert sum((left & right).values()) == 64
    print("Type one matches with v supported on z=0", 64)


if __name__ == "__main__":
    reads()
    masks()
    unordered()
