"""Finite test-register example for bank.md. Run with Python 3.

Take d=m=8, beta=13/2048, a=1/2, tau=1/8192. Use all 256 boxes
|v_j - a*epsilon_j| <= 1/512 around sign centers. We check designated
test flags only, with two extra wrong bits. This does not simulate the
compiler, the length promise, general witnesses or the asymptotic budget.
"""
from collections import Counter


WALSH = tuple(range(8))
PERMUTED = (0, 1, 2, 3, 4, 6, 7, 5)  # L cycles the three nonzero labels.
MASKS = range(4)  # Independently negate columns 0 and 1 of the all-plus word.
TICKS = 26  # beta*a/tau per raw sign


def chi(i, j):
    return (-1)**bin(i & j).count("1")


def signs(mask):
    return tuple(1 - 2*((mask >> j) & 1) for j in range(8))


def flags(layout, epsilon):
    # Each key names one bit. Its value gives the least and greatest honest bit.
    word = {}
    for l in MASKS:
        for side in (0, 1):
            bank = [s*chi(4*side, j) for j, s in enumerate(signs(l))]
            for row, r in enumerate(layout):
                raw = sum(chi(r, j)*bank[j]*epsilon[j] for j in range(8))
                x = TICKS*abs(raw)
                # A box changes x by at most 8*26/256 < 1 tick. The integer
                # center misses every boundary. Depth 8 and beyond are clear.
                assert 8*TICKS < 256 and x < 256
                for depth in range(9):
                    t = 1 << depth
                    assert x not in (t, 2*t)
                    word[l, side, row, depth] = (x >= 2*t, x > t)
    return word


def pairs(offset, masks=MASKS):
    terms = [((l, 0, y, j+offset), (l, 1, 4+y, j))
             for l in masks for y in range(4) for j in range(8)]
    assert len({bit for term in terms for bit in term}) == 2*len(terms)
    return terms


def span(word, terms):
    # Disjointness makes both extrema attainable and each flip costs at most one.
    return (sum(word[x][0] and not word[z][1] for x, z in terms),
            sum(word[x][1] and not word[z][0] for x, z in terms))


def check():
    terms, first = pairs(1), pairs(1, [0])
    assert len(terms) == 128
    counts = [Counter(), Counter()]
    minima, single = [], []
    for e in range(256):
        left, right = [flags(layout, signs(e)) for layout in (WALSH, PERMUTED)]
        assert span(left, terms) == (0, 0)
        minima.append(span(right, terms)[0])
        single.append(span(right, first)[0])
        for totals, word in zip(counts, (left, right)):
            # Clear every gray bit for the uniform laws used against affine tests.
            totals.update({bit: lo for bit, (lo, hi) in word.items()})
        if e == 0:
            # At the all-plus center only mask 3 forces terms, at y=2,
            # depths j=0,...,4. The two unhalved magnitudes are 104 and 0.
            assert span(right, terms) == (5, 6)
            # Equal depths allow a common honest count, e.g. six.
            assert span(left, pairs(0)) == (0, 11)
            assert span(right, pairs(0)) == (6, 17)

    assert Counter(minima) == {5: 104, 10: 128, 11: 24}
    assert min(minima) - 2 > 2
    print("With two errors on 128 disjoint terms, Walsh <= 2 and permuted >= 3")
    # Equal mean words give every affine score the same mean on both layouts.
    expected = (186, 186, 186, 186, 186, 74, 18, 0, 0)
    for totals in counts:
        assert len(totals) == 576
        assert all(n == expected[depth] for (*_, depth), n in totals.items())
    print("Common set counts out of 256 at every block and row by depth", expected)

    # A pair with sign mask s at center e is the all-plus pair at e XOR s.
    # Translate all masks and e together to fix the first mask to zero. For
    # each triple, some center lets every term vanish with honest gray choices.
    assert all(m == sum(single[e ^ s] for s in MASKS) for e, m in enumerate(minima))
    zeros = [{e for e in range(256) if single[e ^ s] == 0} for s in range(256)]
    assert all(zeros[0] & a & b for a in zeros for b in zeros)
    print("Every bank of three such pairs admits zero for this statistic")


if __name__ == "__main__":
    check()
