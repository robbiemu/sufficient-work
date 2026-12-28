"""Independent exact checks of the four-draw, common-register tables.

Run with Python 3.11 and assertions enabled. Uses no project imports.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, isqrt


FIRST = ((1, 1), (2, 2), (4, 7), (11, 20))
LOW, HIGH = (2, 4), (3, 6)
C = F(1565, 7252)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def square(x):
    return dot(x, x)


def mixed():
    """All placements without relabeling. Project each used word's targets."""
    def cost(placed, decisions):
        result = 0
        for w in set(decisions):
            left, right, target = [], [], []
            for i, label in enumerate(placed):
                if decisions[i] == w:
                    left.extend(FIRST[placed[i//2*2]])
                    right.extend(FIRST[placed[i//2*2+1]])
                    target.extend((LOW, HIGH)[label//2])
            a, b, c = square(left), dot(left, right), square(right)
            x, y = dot(left, target), dot(right, target)
            assert a*c > b*b
            result += square(target) - F(c*x*x-2*b*x*y+a*y*y, a*c-b*b)
        return result / 4

    counts = Counter(min(cost(p, d) for d in product(range(2), repeat=4))
                     for p in permutations(range(4)) if p.index(0)//2 != p.index(1)//2)
    assert counts == {x: 4 for x in (C, F(5, 4), F(101, 292), F(2909, 2768))}
    assert min(counts) == C < F(93, 200)**2
    margin = F(18, 5) * (1-F(93, 200))**2
    assert 16*margin > 10 and 4*margin > 4 and F(72, 5) > 8
    print("mixed, 16 placements x 16 decisions, minimum", min(counts))
    print("smaller split lower coefficients, odd and even, exceed", 16*margin, 4*margin)


def ball(length, limit):
    if length == 0:
        yield ()
        return
    rad = isqrt(limit)
    for v in range(-rad, rad+1):
        for rest in ball(length-1, limit-v*v):
            yield (v,) + rest


def transverse(low):
    a, b, f, g = low
    return b-a, g-f-2*(b-a)


def minors(T, errors):
    a, b, f, g, c, h, l, j = errors
    # Take the minor against the difference row in the original two slots.
    return [(g-f)*x - (b-a)*y for x, y in
            ((T+a, 2*T+f), (4*T+c, 11*T+l), (7*T+h, 20*T+j))]


def divisibility():
    # Evaluate the linear minors at 0 and 1 to eliminate T.
    count, largest, exceptional, narrow = 0, 0, set(), set()
    for e in ball(8, 7):
        s, t = transverse(e[:4])
        if abs(t) < 4:
            continue
        count += 1
        p, q, r = minors(0, e)
        x, y, z = minors(1, e)
        J = gcd(x*q-p*y, x*r-p*z)
        largest = max(largest, J)
        if J == 0:
            assert abs(t) <= 6
            if abs(t) == 6:
                exceptional.add(e)
            if square(e) <= 3:
                narrow.add(e)
    assert (count, largest, len(exceptional)) == (2684, 67, 46)
    print("eligible error tuples, largest J, J=0 cases at |t|=6 counting both signs",
          count, largest, len(exceptional))

    def coefficients(e, T):
        # Evaluate H_i = A_i P + B_i D using the original slots.
        a, b, f, g, c, h, l, j = e
        d, *nums = minors(T, e)
        return tuple((F(n, d), F((T+a)*v-(2*T+f)*u, d))
                     for n, (u, v) in zip(nums, ((4*T+c, 11*T+l), (7*T+h, 20*T+j))))

    survivors = set()
    for e in exceptional | narrow:
        assert minors(0, e) == [0, 0, 0]
        coeff = coefficients(e, 4)
        assert all(a == b and (2*a).denominator == 1 and (y-x).denominator == 1
                   for (a, x), (b, y) in zip(coeff, coefficients(e, 8)))
        parity = tuple(p for p in range(2)
                       if all((a*p+x).denominator == 1 for a, x in coeff))
        if e in narrow:
            # For D_i = -1, negate the column first.
            assert abs(transverse(e[:4])[1]) == 4 and not parity
        elif parity:
            a, x = coeff[1]
            direction = F(6, transverse(e[:4])[1])
            assert 0 < x-4*direction < a
            # Positive direction forces both P entries negative.
            if direction < 0:
                survivors.add((e, parity))
    assert survivors == {((-1, 2, 0, 0, -1, -1, 0, 0), (1,)),
                         ((-2, 1, 0, 0, 1, 1, 0, 0), (0,))}
    print("diverging determinants, surviving errors and allowed parities", sorted(survivors))
    print("wider cap, E<=3 and |t|>=4, all J=0 cases excluded", len(narrow))


def bounded():
    # No J filter. Generate x from the integer row D and Dx=s, Dy=t.
    groups = defaultdict(list)
    for low in ball(4, 7):
        s, t = transverse(low)
        if abs(t) >= 4:
            groups[s, t].append(low)
    samples = {}
    for det in range(1, 213):
        # After exponent 8 the residues are periodic for each of these moduli.
        samples[det] = {4**d % det: 4**d for d in range(8, 220)}.values()
    hits = set()
    candidates = 0
    for (s, t), errors in groups.items():
        for y, Y in product(range(1, abs(t)), repeat=2):
            if y+Y < 6:
                continue
            for i in range(-13, 14):
                j, rem = divmod(t-i*y, Y)
                if rem or abs(j) > 13:
                    continue
                for det in range(max(y, Y), 213):
                    x, rem = divmod(s*y+j*det, t)
                    X, rem2 = divmod(s*Y-i*det, t)
                    if rem or rem2:
                        continue
                    z, Z = 2*x+y, 2*X+Y
                    assert x*Z-X*z == det and i*x+j*X == s
                    assert 2*(max(abs(x), abs(X))+max(abs(z), abs(Z))) < 4**8
                    if max(abs(4*Z-11*X), abs(11*x-4*z),
                           abs(7*Z-20*X), abs(20*x-7*z)) > det:
                        continue
                    candidates += 1
                    for T in samples[det]:
                        def fits(u, v):
                            p, q = u*Z-v*X, v*x-u*z
                            return p % det == q % det == 0 and max(abs(p), abs(q)) <= T*det
                        for a, b, f, g in errors:
                            if not (fits(T+a, 2*T+f) and fits(T+b, 2*T+g)):
                                continue
                            low = (a, b, f, g)
                            for c, h, l, k in ball(4, 7-square(low)):
                                if fits(4*T+c, 11*T+l) and fits(7*T+h, 20*T+k):
                                    e = low + (c, h, l, k)
                                    hits.add((square(e), abs(t), y, Y, det, x, X, e))
    counts = Counter(row[:5] for row in hits)
    assert counts == {(4, 6, 5, 3, 32): 2, (6, 6, 5, 3, 32): 8,
                      (7, 7, 5, 1, 67): 2, (7, 7, 5, 6, 67): 2, (7, 7, 6, 1, 67): 2}
    for _, m, y, Y, det, x, X, e in hits:
        if det == 32:
            assert (x, X) == (9, -1) and abs(e[0]) == 1
            assert e[:4] == (e[0], -e[0], -e[0], e[0])
        else:
            assert e[7]-2*e[5] == 0
    print("bounded determinants, candidate first-word systems and survivors",
          candidates, len(hits))
    for key in sorted(counts):
        print(key, counts[key])


def small_second():
    # The coefficient of x in the low word must be constant in T for fixed x,y.
    def theta(T, p, q, low):
        a, b, f, g = low
        u, v = f-2*a, g-2*b
        return F((2*T+p)*v-(4*T+q)*u, (T+a)*v-(T+b)*u)

    def possible(limit, minimum_t, second, minsum, scale):
        for low in ball(4, limit):
            s, t = transverse(low)
            if abs(t) < minimum_t:
                continue
            for p, q in ball(2, second):
                coef = theta(64, p, q, low)
                if coef != theta(128, p, q, low):
                    continue
                if limit == 9:
                    assert low in ((2, -2, 0, 0), (-2, 2, 0, 0)) and p == q == 0
                maxy = abs(t)-1 if scale == 0 else abs(t)//scale
                for y in product(range(maxy+1), repeat=2):
                    if sum(y) < minsum:
                        continue
                    a, b, f, g = low
                    if (f-2*a) % gcd(*y) or (g-2*b) % gcd(*y):
                        continue
                    if abs(t) in (2, 4, 8) and coef.denominator == 1:
                        # Second coefficient is (2T+q-p-s*coef)/t.
                        if any((q-p-s*coef)*v % t for v in y):
                            continue
                    yield low, (p, q), y

    strict = sorted(possible(9, 8, 1, 7, 2))
    wider = sorted(possible(3, 2, 0, 4, 0))
    even = sorted(possible(1, 2, 0, 4, 1))
    assert strict == [((a, -a, 0, 0), (0, 0), (4, 4)) for a in (-2, 2)]
    assert wider == [((a, -a, 0, 0), (0, 0), (2, 2)) for a in (-1, 1)]
    assert len(even) == 4 and all(e[2:] == (0, 0) and y == (2, 2) for e, _, y in even)
    print("small second residuals, strict odd, wider, strict even",
          len(strict), len(wider), len(even))
    # For each r, the largest possible first entry below the upper cap
    # occurs at the first integer multiplier strictly above the lower cutoff.
    for total, cap, positive in ((F(3, 2), 1, True), (3, F(7, 4), False), (3, 2, True)):
        for r in (1, 2, 4, 8, 16):
            m = (F(10, r)-cap)//total+1
            value = F(10, r)-total*(max(1, m) if positive else m)
            assert value <= total-cap
    assert F(10, 8) == 3-F(7, 4)


def witnesses(T):
    # Explicit integer matrices, original first slots, two second words.
    # The sign choices for signed rectangles are checked below.
    j = round(F(17*(T+1), 61))
    s = (T+32) % 5
    q7 = 8 + square((5*j-T-1, 6*j-2*T-2))
    q4 = 2*((2*T-96+3*s)//5)**2
    if T == 256:
        assert (q4, q7) == (14450, 17341)
    else:
        assert F(8, 61) < F(q7, 2*T*T) < F(q4, 2*T*T) < F(4, 25)
    M = ((T//4-1, 2-T//4), (T//4+1, -2-T//4))
    H = ((7*T//16, 5*T//16), (5*T//8, 7*T//8))
    yield T, "strict", M, H, (7, 3), (18, 10), (24-T, 12-T), (4, 4), 10, 0
    M = ((T//16, 1-T//16), (T//16, -1-T//16))
    H = ((11*T//32, 13*T//32), (5*T//8, 7*T//8))
    yield T, "signed", M, H, (14, -2), (32, 0), (48-T, -T), (4, 4), 8, 0
    yield T, "strict", M, H, (14, -2), (32, 0), (49-T, 1-T), (4, 4), 8, 2
    M = ((0, 2), (1, 3))
    H = ((4-T//2, 15-T//2), (7-T, 27-T))
    x, z = (4-T//2, T//2-1), (-T, T)
    yield T, "signed", M, H, x, z, (T-1, T), (-8, 2), 7, 9
    yield T, "both", M, H, x, z, (T, T), (-8, 2), 7, 8
    M = ((1, 5), (2, 6))
    H = ((7-T//2, 29-T//2), (13-T, 53-T))
    x, z = (4-T//4, T//4-1), (-T//2, T//2)
    yield T, "strict", M, H, x, z, (T-1, j), (-8, 2), 7, q7
    M = ((3*T//32, 1-5*T//32), (3*T//32, -1-5*T//32))
    H = ((15*T//32, 7*T//32), (27*T//32, 19*T//32))
    w = (s-T, (3*(s-T)-96)//5)
    yield T, "strict", M, H, (9, -1), (23, 1), w, (5, 3), 4, q4
    M = ((T-4, 5-T), (T+4, -5-T))
    H = ((T, 0), (T, T))
    yield T+5, "signed", M, H, (4, 3), (11, 9), (15-T, 12-T), (3, 3), 4, 0
    M = ((T//8, 1-T//8), (T//8, -1-T//8))
    H = ((11*T//16, 13*T//16), (5*T//4, 7*T//4))
    yield 7*T//4, "signed", M, H, (7, -1), (16, 0), (24-T, -T), (2, 2), 2, 0
    M = (M[0], (T//8, -T//8))
    yield 2*T, "signed", M, H, (7, -1), (16, 0), (32-2*T, -2*T), (2, 2), 1, 0
    yield 2*T, "strict", M, H, (7, -1), (16, 0), (33-2*T, 1-2*T), (2, 2), 1, 1


def nearest(T, mat, target, box):
    # Scan one integer coordinate. On each slice the clipped nearest integer
    # to the quadratic vertex is optimal for the other coordinate.
    (a, b), (c, d) = mat
    (first, last), (lo, hi) = box
    denom = b*b+d*d
    best = None
    for i in range(first, last+1):
        u, v = T*target[0]-a*i, T*target[1]-c*i
        j = max(lo, min(hi, (2*(b*u+d*v)+denom)//(2*denom)))
        value = (u-b*j)**2+(v-d*j)**2
        if best is None or value < best:
            best = value
    return best


def examples():
    total = 0
    for d in range(4, 41):
        T = 4**d
        checks = []
        for cap, kind, M, H, x, z, w, h, E, Q in witnesses(T):
            total += int(d >= 5)
            intervals = {"strict": [(-cap+1, cap-1)], "both": [(-cap, cap)],
                         "signed": [(-cap, cap-1), (-cap+1, cap)]}[kind]

            def fits(box, rows):
                return all(lo <= row[i] <= hi for i, (lo, hi) in enumerate(box)
                           for row in rows)

            boxes = [box for box in product(intervals, repeat=2)
                     if fits(box, M+H+(x, z))]
            assert any(fits(box, (w, h)) for box in boxes)
            for targets, words, expected in ((FIRST, (x, z), E), ((LOW, HIGH), (w, h), Q)):
                values = []
                for idx, target in enumerate(targets):
                    costs = [sum((dot(row, word)-T*t)**2 for row, t in zip(mat, target))
                             for mat in (M, H) for word in words]
                    designated = idx if len(targets) == 4 else 3*idx
                    assert costs[designated] == min(costs)
                    values.append(costs[designated])
                assert sum(values) == expected
            if d == 4 and kind == "strict" and E in (4, 7):
                print("small-width boundary, T=256, strict, E and Q", E, Q)
            if d in (5, 6):
                minima = min(((nearest(T, M, LOW, box), nearest(T, H, HIGH, box))
                              for box in boxes), key=sum)
                assert sum(minima) == Q
                if Q:
                    checks.append((kind, E, minima))
        if checks:
            print("T", T, "nonzero second minima (format, E, (low, high))", checks)
    print("explicit book and cell checks, d=5..40", total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    mixed()
    divisibility()
    bounded()
    small_second()
    examples()
