"""Finite identities for mass.md, offset.md and rechoose.md. Run with assertions on."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def character(a, b):
    return (-1) ** (a & b).bit_count()


def orthogonal(rows):
    size = len(rows)
    assert all(len(row) == size and set(row) <= {-1, 1} for row in rows)
    assert all(sum(x*y for x, y in zip(a, b)) == 0 for a, b in combinations(rows, 2))


def merge(left, right):
    assert len(left) == len(right)
    return [a + [s*x for x in b] for s in (1, -1) for a, b in zip(left, right)]


def packets():
    # t=2. Each private slice can independently negate one of its two rows.
    widths = [1, 1, 2, 4]
    actual = [[] for _ in range(16)]
    raw_widths = []
    for signs in product((0, 1), repeat=sum(widths)):
        blocks = []
        v = []
        offset = 0
        contrib = [0, 0]
        for group, w in enumerate(widths):
            rows = []
            x = [0] * (2*w)
            for packet in range(2):
                x[packet*w] = (w*100 + packet) * (-1)**(packet+group)
                for j in range(1, w):
                    x[packet*w+j] = (-1)**(group+packet+j)
            v.extend(x)
            for out in range(w):
                toggle = (out + group) % 2
                for y in (0, 1):
                    row = [character(packet, y) * character(out, j)
                           for packet in range(2) for j in range(w)]
                    if y == toggle:
                        value = sum(a*b for a, b in zip(row, x))
                        contrib[y] += abs(2*value) * (8//w)
                        if signs[offset + out]:
                            row = [-a for a in row]
                    rows.append(row)
            blocks.append(rows)
            offset += w
        table = merge(merge(merge(*blocks[:2]), blocks[2]), blocks[3])
        orthogonal(table)
        raw_widths.append(contrib)
        for i, row in enumerate(table):
            actual[i].append(sum(a*b for a, b in zip(row, v)))
    assert all(widths == raw_widths[0] for widths in raw_widths)
    assert raw_widths[0] == [sum(max(a)-min(a) for a in actual[y::2]) for y in range(2)]
    print("unequal packets", len(raw_widths), "completions, total widths", raw_widths[0])

def offsets():
    # Fold the mask into the row. Write b_j below for the masked offset.
    v = (1, -2, 3, -4)
    b = (4, 3, -2, -1)
    roots = [Q(j+1, 8) for j in range(4)]
    checked = omitted = 0
    for row in product((-1, 1), repeat=4):
        def excess(w):
            return sum(a*x for a, x in zip(row, w))**2 - sum(x*x for x in w)

        for subset in range(16):
            sites = [j for j in range(4) if subset & 1 << j]
            for signed in product((-1, 1), repeat=len(sites)):
                offset = [0]*4
                for j, z in zip(sites, signed):
                    offset[j] = row[j]*b[j]*z
                target = excess([vi + oi for vi, oi in zip(v, offset)])
                pred = (1-sum(roots[j]**2 for j in sites))*excess(v)
                for j in sites:
                    term = [x * roots[j] for x in v]
                    term[j] += offset[j]/roots[j]
                    pred += excess(term)
                omitted += int(pred != target)
                for i, j in combinations(sites, 2):
                    term = [0]*4
                    term[i] = roots[j]*offset[i]/roots[i]
                    term[j] = roots[i]*offset[j]/roots[j]
                    pred += excess(term)
                assert pred == target
                checked += 1
    assert checked == 16 * 3**4 and omitted > 0
    print("affine identities", checked, "wrong without pairs", omitted)

def rechoose():
    # Numerators for theta*s, denominator 16. The second label negates f.
    # These are algebraic test states, not the large-order asymptotic parameters.
    a, b, c, e, f, j = 1, 2, 4, 8, 14, 7
    fixed = (a, b, c, e, f)
    cases = 0
    for remaining in product((-1, 1), repeat=7):
        switch = (1, *remaining)
        rows = [[character(x, y) * (switch[x >> 2] if y & 3 == 3 else 1)
                 for y in range(32)] for x in range(32)]
        orthogonal(rows)
        assert all(value == 1 for value in rows[0])
        assert all(row[y] == character(x, y)
                   for x, row in enumerate(rows) for y in fixed)
        assert all(row[b]*row[c] == row[e]*row[f] for row in rows)
        mu = sum(row[a]*row[j]*row[b]*row[c] for row in rows)
        assert mu == 4*sum(switch)
        for u, v in ((0, 0), (1, 1), (-1, -1), (1, -1), (-1, 1)):
            actual = sum(
                (16+s*r[a]*11)*(16+s*r[j]*11) *
                ((16+s*r[b]*u)*(16+s*r[c]*11) +
                 (16+s*r[e]*v)*(16-s*r[f]*11))
                for r in rows for s in (-1, 1))
            assert actual == 32*4*16**4 + 2*mu*11**3*(u-v)
            cases += 1
    print("quartic state checks", cases)


def prefixes():
    p = 256
    prior = [0]*p
    peak = 0
    for t in range(p):
        phase = (-1)**((t & (t >> 1) & 0x55).bit_count())
        word = [phase * character(t, x) for x in range(p)]
        assert sum(a*b for a, b in zip(prior, word)) == 0
        prior = [a+b for a, b in zip(prior, word)]
        peak = max(peak, max(map(abs, prior)))
    assert peak**2 <= 25*p
    print("orthogonal prefix length", p, "maximum absolute prefix", peak)


if __name__ == "__main__":
    packets()
    offsets()
    rechoose()
    prefixes()
