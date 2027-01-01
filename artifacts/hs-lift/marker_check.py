"""Exact small completion checks for marker.md and parallel.md. Python 3.10+."""
from itertools import product
from math import log, sqrt


def chi(i, j):
    return 1-2*((i & j).bit_count() % 2)


def bent(t):
    return chi(t & (t >> 1), 0x55555555)


def rotate(t, n):
    return (2*t) % n + (2*t)//n


def p(j, t, b, c, h, n):
    v = (t, rotate(t, n), t ^ 1, t)[h]
    return (-1)**c * chi(j, v)


def q(j, t, b, c, h, n):
    return (-1)**b * chi(j, t)


def basis(rows):
    # Exclude g,u, all p_j, all q_j. Build the complement columns.
    n = rows[0][-1]
    for j, b1, c1, h1 in product(range(n), range(2), range(2), range(4)):
        if (not j and not b1 and not c1 and h1 in (0, 1)) or (b1 != c1 and not h1):
            continue
        yield [(p(j, t, b, c, h, n) if (b1, c1) == (0, 1)
                else chi(j, t)*chi(b1, b)*chi(c1, c))*chi(h, h1)
               for t, b, c, h, n in rows]


def pack(values):
    return int("".join("1" if x == -1 else "0" for x in values), 2)


def join(b1, b2, length):
    # The same named match twice is legal if relative signs differ.
    ones = (1 << length)-1
    return [(x << length) | (y ^ t) for x, y in zip(b1, b2, strict=True)
            for t in (0, ones)]


def build(n, copies, protected, switches):
    # Present the four slices in the join order for this calculation.
    # Name the physical positions explicitly in all observed formulas.
    order = (1-protected, 2, protected, 3)
    rows = [(t, b, c, h, n) for t, b, c, h in product(range(n), range(2), range(2), range(4))]
    length = len(rows)*copies
    d = 4*length
    ones = (1 << d)-1
    outside = list(basis(rows))
    assert len(outside) == len(rows)-(2*n+2)
    prefix = []
    other = []
    for w in range(copies):
        for x, y in product(range(2), repeat=2):
            for col in outside:
                full = pack(chi(k, 2*x+y)*(-1)**(x*(copies > 1 and z == copies-1))*chi(w, z)*a
                            for k in order for z in range(copies) for a in col)
                (other if w else prefix).append(full)
            if w:
                test = pack(chi(k, 2*x+y)*chi(w, (z+x) % copies)
                            for k in order for z in range(copies) for _ in rows)
                (prefix if w.bit_count() == 1 else other).append(test)

    def row(k, z, a):
        t, b, c, h, _ = a
        u = chi(1, h)
        f = (-1)**b*bent(t)
        ps = [p(j, *a) for j in range(n)]
        qs = [q(j, *a) for j in range(n)]
        if k == protected:
            return [f, *ps, u, *(f*chi(j, t) for j in range(1, n))]
        if k == 1-protected:
            for j in range(n):
                if (z, j) in switches:
                    ps[j], qs[j] = -qs[j], ps[j]
        return [u, *ps, *qs]

    def part(k):
        columns = zip(*(row(k, z, a) for z in range(copies) for a in rows), strict=True)
        result = [0]
        for col in columns:
            result.extend(pack(val*chi(w, i//len(rows)) for i, val in enumerate(col))
                          for w in range(copies))
        return result

    left, right = join(part(order[0]), part(2), length), join(part(protected), part(3), length)
    right[1], right[2] = right[2], right[1]
    joined = join(left, right, 2*length)
    assert joined[0] == 0
    marker = pack(((-1)**b*bent(t) if k == protected else 1 if k < 2 else
                   -1 if k == 2 else chi(1, h))
                  for k in order for z in range(copies) for t, b, c, h, _ in rows)
    assert joined[2] == marker
    table = prefix + other + joined
    assert len(table) == d
    # Packed columns, up to an allowed final sign change on active slots.
    for i, col in enumerate(table):
        assert all((col ^ prev).bit_count() == d//2 for prev in table[:i])

    signed = [0]*d
    for j, v in product(range(n), range(2)):
        def active_rows():
            for k in order:
                for z in range(copies):
                    for a in rows:
                        old = p(j, *a)
                        new = -q(j, *a) if k == 1-protected and (z, j) in switches else old
                        if k > 1 or old != q(j, *a):
                            assert old == new
                        yield (-1)**(k*v)*new

        vals = list(active_rows())
        idx = 4*(1+(j+1)*copies) + (1 if protected else 3)*v
        assert pack(vals) == joined[idx] ^ (ones if v and not protected else 0)
        for t, val in enumerate(vals):
            signed[t] += bent(j)*(-1)**(v*protected)*val
    assert max(map(abs, signed)) == 2*int(sqrt(n))
    return d


def carry():
    # Encode a mean by an integer in 0,1,2 (divide by 2).
    for L in (2, 4, 8):
        survivors = []
        for mu in product(range(3), repeat=L):
            if mu[-1] == 1:
                continue
            if all(sum((chi(w, z)-chi(w, (z+1) % L))*mu[z] for z in range(L)) == 0
                   for w in range(1, L) if w.bit_count() == 1):
                survivors.append(mu)
        assert survivors == [(0,)*L, (2,)*L]
    print("Endpoint propagation at 2,4,8 copies passed")


if __name__ == "__main__":
    carry()
    for mode in (0, 1):
        for code in range(16):
            assert build(4, 1, mode, {(0, j) for j in range(4) if code >> j & 1}) == 256
        for L in (2, 4):
            assert build(4, L, mode, {(z, j) for z in range(L) for j in range(4)
                                       if z == j or (z+2*j) % 3 == 0}) == 256*L
    print("32 single-copy and 4 multiple-copy completions passed")
    d = 1 << 20
    n = 256
    L = d//(64*n)
    assert n/4 < 16*log(4*d) <= n
    budget = sqrt(4*n*log(4*d))
    assert L*(n-budget) >= d//128
    print("d, n, L, active-only lower bound rounded up", d, n, L, int(L*(n-budget))+1)
