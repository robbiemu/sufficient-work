"""A seven-row pilot bound via the 27-edge tail on a uniform 31 of 57."""
from fractions import Fraction as Q
from math import comb
from moments import brute_check, functional, minorant

# End of U interval, r, t, s, gamma in hundredths, delta in hundredths
ROWS = {
    85: (
        (11, 21, 25, 30, 436, 10),
        (49, 20, 25, 31, 354, 12),
        (97, 19, 25, 32, 354, 14),
        (131, 18, 25, 33, 522, 13),
        (197, 17, 25, 34, 757, 12),
        (283, 16, 26, 35, 767, 11),
        (601, 14, 26, 38, 895, 9),
        (1601, 9, 26, 46, 477, 8),
        (6803, -2, 26, 63, 897, 4),
    ),
    86: (
        (107, 20, 25, 32, 400, 10),
        (493, 17, 25, 37, 595, 6),
        (1901, 9, 26, 48, 1239, 4),
        (6963, -2, 26, 66, 1351, 4),
    ),
    87: (
        (167, 19, 25, 33, 716, 12),
        (601, 16, 26, 38, 987, 6),
        (1999, 9, 26, 49, 1088, 4),
        (7125, -2, 26, 66, 1184, 4),
    ),
    88: (
        (139, 19, 25, 33, 908, 14),
        (345, 17, 25, 37, 1053, 8),
        (831, 14, 26, 41, 1369, 6),
        (2201, 9, 26, 49, 1840, 4),
        (7289, -2, 26, 66, 1018, 4),
    ),
}
N, K = 57, 31


def atom(m, u, w):
    ell = 2*m-3*N
    return (Q(1, 27) + Q(m, comb(N, 2))
            + (310+Q(2, N)*(-48*ell+29*u)+Q(270, comb(N, 2))*(w+m))/1000)


def collision_check():
    den = comb(55, 29)
    hits = {(x, y): sum(comb(x, u)*comb(y, u)*comb(55-x-y, 29-2*u)
                        for u in range(min(x, y, 14)+1))
            for x in range(56) for y in range(min(x, 55-x)+1)}
    cases = 0
    for a in range(57):
        for b in range(a+1):
            q = 310 - 48*(a+b-6) + 29*((a-3)**2+(b-3)**2)
            for h in range(b+1):
                if a+b-2*h <= 55:
                    assert 1000*hits[a-h, b-h] <= (q+270*h)*den
                    cases += 1
    print("collision parameter triples", cases)


def certify(m, lo, row, cutoff=26, verbose=True):
    hi, r, t, s, gg, dd = row
    assert hi > lo
    gamma, delta = Q(gg, 100), Q(dd, 100)
    poly = minorant(r, t, s)
    for x in range(m+1):
        assert x == cutoff or poly(x) <= int(x > cutoff)
    assert poly(cutoff) >= 0
    one, aw, ac, aa, ab, af, al, at, ah, aj, az = functional(poly, N, K, m)
    assert af >= 0 and al < 0 and ah >= 0 and aj < 0
    g = ab + aj/4
    eta = (g+4*al+3*af)/(-al)
    weight = {}
    for x in range(-3, 54):
        p = (ac*x**3/6 + aa*comb(x+3, 4))/(-al)
        v = gamma*x*x + p + delta*(x*(x+1))**2/2
        if x == -3:
            assert v >= 0
            continue
        weight[x] = v/(x+3)
        for y in range(-2, x+1):
            lhs = Q((2+y)*x*x+(2+x)*y*y, 2) - eta*x*y
            assert lhs <= weight[x]+weight[y]+delta*x*(x+1)*y*(y+1)

    def bound(u):
        w = Q(u+10*m-9*N, 2)
        ell = 2*m-3*N
        d = u+3*ell
        return (one + aw*w + az*w*(w-1)/2 + ac*(N+Q(11, 6)*ell+u)
                + g*(4*m+2*d) + af*(4*m+4*d)
                + al*(4*w+4*d+gamma*u+delta*(u+ell)**2/2)
                + min(0, (at-3*aj/4)*w/3) - poly(cutoff)*atom(m, u, w))

    left, right = bound(lo), bound(hi)
    assert 2*bound(Q(lo+hi, 2)) >= left+right
    if verbose:
        print("U", lo, hi, "endpoints", f"{float(left):.9f}", f"{float(right):.9f}")
    return min(left, right)


def example():
    # Head order 0..63. Full order reverses the last seven across the
    # earlier rows, except for three comparisons with the isolated row 0.
    blocks = [5]*8+[2]*8
    full = [63, 62, 61, 60, 0, 59, 58, 57]
    pos = 1
    for size in blocks:
        full.extend(reversed(range(pos, pos+size)))
        pos += size
    assert pos == 57 and sorted(full) == list(range(64))
    edges = [(x, y) for i, x in enumerate(full) for y in full[i+1:] if x > y]
    assert len(edges) == 505 and sum(x >= 57 for x, y in edges) == 417
    degree = [sum(i in e for e in edges) for i in range(64)]
    assert degree == [4]+[11]*40+[8]*16+[62]*3+[63]*4
    spread = sum(d*d for d in degree)-Q(1010**2, 64)
    signed = sum((38-degree[x])*(38-degree[y]) for x, y in edges)
    assert spread > 9000 and signed < 0
    table = {(0, 0): 1}
    for size in blocks:
        new = {}
        for (n, s), count in table.items():
            for j in range(size+1):
                key = n+j, s+comb(j, 2)
                new[key] = new.get(key, 0)+count*comb(size, j)
        table = new
    good = total = 0
    for r in range(8):
        for marked in range(4):
            if not 0 <= r-marked <= 4:
                continue
            for isolated in range(2):
                for (n, s), count in table.items():
                    if n+r+isolated != 32:
                        continue
                    weight = count*comb(3, marked)*comb(4, r-marked)
                    total += weight
                    if s+32*r-comb(r+1, 2)-marked*isolated <= 57:
                        good += weight
    assert total == comb(64, 32) and 20*good < total
    print("example spread", spread, "signed edge sum", signed,
          "passes", good, "of", total, f"{good/total:.10f}")


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    brute_check()
    collision_check()
    assert list(ROWS) == list(range(85, 89))
    worst = 0
    for m, rows in ROWS.items():
        print("ordinary edges", m)
        lo = abs(2*m-3*N)
        lower = 1
        for row in rows:
            lower = min(lower, certify(m, lo, row))
            lo = row[0]
        assert lo == 2*comb(m, 2)-10*m+9*N
        risk = (comb(N, 32)+comb(N, 31)*(7-(92-m)*lower))/comb(64, 32)
        print("lower bound", lower, f"{float(lower):.10f}")
        print("pilot upper bound", risk, f"{float(risk):.10f}")
        worst = max(worst, risk)
    assert worst < Q(1, 20)
    print("overall", worst, f"{float(worst):.10f}")
    example()


if __name__ == "__main__":
    main()
