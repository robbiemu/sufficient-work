"""Independent rational checks. Run from the project root with Python 3.11."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path


TRANSCRIPT = Path("artifacts/tc-overnight/shared/theory/bounded_bits.txt")
SPEC = ((1, 1, 1), (1, 1, 2), (1, 1, 3), (1, 2, 1),
        (2, 1, 1), (2, 2, 1), (2, 1, 2), (1, 2, 2))
Y = (0, 4, 8, 8)
Z = (0, 0, 4, 8)


def tables(joint=False):
    if joint:
        yield from product(product(range(2), repeat=4), repeat=3)
        return
    for a, b, c, d, e, f, g, h in product(range(2), repeat=8):
        yield (a, b, c, c), (d, e, d, d), (f, f, g, h)


def error(s, den, indices, targets, M):
    """Integer regression statistics for weights s/den, private range [-M,M]."""
    result = F(sum(y*y for y in targets))
    for i in (0, 1):
        ss = sy = 0
        for x, j, y in zip(s, indices, targets, strict=True):
            if i == j:
                ss += x*x
                sy += x*y
        if ss:
            if M is None or den*abs(sy) <= M*ss:
                result -= F(sy*sy, ss)
            else:
                result -= F(2*den*M*abs(sy) - M*M*ss, den*den)
    assert result >= 0
    return result / 4


def exact_faces():
    # An exact 0,4,8 field either uses a zero weight or has both positives
    # sharing one private word, so the smaller weight is half the larger.
    for joint, expected in ((False, (4, 2)), (True, (F(10, 3), F(4, 3)))):
        for M in (None, 16):
            left, right = [], []
            count = 0
            for u, v, w in tables(joint):
                count += 1
                for book in ((0, 2), (2, 0), (1, 2), (2, 1)):
                    s = tuple(book[i] for i in u)
                    p = error(s, 2, v, Y, M)
                    q = error(s, 2, w, Z, M)
                    if q == 0:
                        left.append(p)
                    if p == 0:
                        right.append(q)
            assert count == (4096 if joint else 256)
            assert (min(left), min(right)) == expected
        print("joint" if joint else "local", count, "exact faces uncapped and A=4", *expected)


def slope(M, t):
    return 128*t/(2+t*t)**2 - M*(4-M*t)/2


def finite_cap(lines):
    ts = [F(i, 32) for i in range(33)]
    total = active = 0
    for M in (8, 9, 16, 64, 256):
        lo, hi = F(0), F(4, M)
        for _ in range(45):
            t = (lo + hi)/2
            if slope(M, t) <= 0:
                lo = t
            else:
                hi = t
        j = int(lo * 10**6)
        assert slope(M, F(j, 10**6)) < 0 < slope(M, F(j+1, 10**6))
        if M > 8:
            A = {9: 3, 16: 4, 64: 8, 256: 16}[M]
            lines.append(f"cap {A} root in millionths {j} {j+1}")
        print("M", M, "root in millionths", j, j+1)
        for t in ts + [lo, hi]:
            f = max(0, 4-M*t)**2 * F(1, 4) + 32*t*t/(2+t*t)
            g = 8*t*t/(1+2*t*t)
            witnessed = False
            for u, v, w in tables():
                s = tuple((t.numerator, t.denominator)[i] for i in u)
                p = error(s, t.denominator, v, Y, M)
                q = error(s, t.denominator, w, Z, M)
                total += M > 8
                if q < 2:
                    active += M > 8
                    assert p >= f and q >= g
                    assert u == (0, 0, 1, 1) and w[2] != w[3]
                    witnessed |= (p, q) == (f, g)
            assert witnessed == (g < 2)
            if M == 16 and t == F(1, 8):
                assert (f, g) == (F(161, 129), F(4, 33)) and slope(M, t) < 0
    lines.append(f"local table evaluations {total} second below two {active}")
    print(lines[-1], "plus", 35*256, "tests at M=8")


def canonical(word):
    rename = {v: j for j, v in enumerate(dict.fromkeys(word))}
    return tuple(rename[v] for v in word)


def orbits(N, k):
    return [w for w in product(range(k), repeat=N) if w == canonical(w)]


def requirements(rows, cols, target):
    """Each private column with a positive target determines weight ratios."""
    anchor = {j: (i, t) for i, j, t in zip(rows, cols, target, strict=True) if t}
    rules = []
    for i, j, t in zip(rows, cols, target, strict=True):
        if j in anchor:
            k, value = anchor[j]
            if i == k:
                if t != value:
                    return None
            else:
                rules.append((i, k, F(t, value)))
                if t:
                    rules.append((k, i, F(value, t)))
    return rules


def consistent(size, rules):
    # Entry i,j is the required finite limit of u_i/u_j. Zero is strict
    # separation. Unknown ratios, including diverging ones, start blank.
    ratios = [[None]*size for _ in range(size)]
    for i in range(size):
        ratios[i][i] = F(1)
    for i, j, r in rules:
        if ratios[i][j] not in (None, r):
            return False
        ratios[i][j] = r
    for k, i, j in product(range(size), repeat=3):
        if ratios[i][k] is not None and ratios[k][j] is not None:
            r = ratios[i][k] * ratios[k][j]
            if ratios[i][j] not in (None, r):
                return False
            ratios[i][j] = r
    return True


def scaled_cost(u, v, w, y, z):
    # On a surviving assignment the positive submatrices are complete.
    # Use each row and column maximum to lower-bound its incident words.
    row = {i: max(a for k, a in zip(u, y) if k == i) for i in set(u)}
    M = max(row.values())
    X = [F(row[i], M) for i in u]  # weight divided by A, M = A squared
    values = []
    for first, indices, labels in ((True, v, y), (False, w, z)):
        col = {j: max(a for k, a in zip(indices, labels) if k == j) for j in set(indices)}
        lower = sum((row[i]*col[j])**2 for i, j, a in zip(u, indices, labels) if a == 0)
        # Private words multiplied by A, with the low first word at the cap.
        private = [M if first and j == v[1] else col[j] for j in indices]
        assert max(private) <= M and max(X) <= 1
        loss = sum((x*s-a)**2 for x, s, a in zip(X, private, labels))
        assert loss*M*M == lower
        values.append(F(lower, len(u)))
    return tuple(values)


def census(m, n, q, lines):
    Q = 2*q+1
    a = [4*Q**i for i in range(m)]
    b = [q*Q**j for j in range(n)]
    c = 2*b[-1]
    grid = list(product(range(m), range(n), range(q)))
    y = [0, c] + [a[i]*b[j] for i, j, _ in grid]
    z = [0, 0] + [a[i]*(k+1) for i, _, k in grid]
    N = len(y)
    rows, first, second = [orbits(N, k) for k in (m+1, n+1, q)]
    total = len(rows)*len(first)*len(second)
    survivors = {}
    for u in rows:
        cv = [(v, requirements(u, v, y)) for v in first]
        cw = [(w, requirements(u, w, z)) for w in second]
        for (v, x), (w, t) in product(cv, cw):
            if x is not None and t is not None and consistent(m+1, x+t):
                survivors[u, v, w] = scaled_cost(u, v, w, y, z)
    I, J, K = zip(*grid)
    predicted = {}
    for j, r, s in product(range(n), range(q), range(q)):
        key = (canonical((m, m, *I)), canonical((j, n, *J)), canonical((r, s, *K)))
        f = F((c*a[-1])**2, N)
        predicted[key] = f*b[j]**2, f*((r+1)**2+(s+1)**2)
    assert survivors == predicted and len(predicted) == n*q*q
    least = tuple(map(min, zip(*survivors.values())))
    assert least in survivors.values()
    lines.append(f"{(m, n, q)} joint orbits {total} passing {len(survivors)} least {least[0]} {least[1]}")
    print(lines[-1], "rejected", total-len(survivors))
    if (m, n, q) == (1, 1, 2):
        for local in (True, False):
            hist = Counter(survivors[tuple(map(canonical, row))] for row in tables(not local)
                           if tuple(map(canonical, row)) in survivors)
            assert hist == ({(256, 128): 8, (256, 512): 8} if local else
                            {(256, 128): 8, (256, 320): 16, (256, 512): 8})


def shrinking_budget(m, n, q):
    a = [4*(2*q+1)**i for i in range(m)]
    b = [q*(2*q+1)**j for j in range(n)]
    c = 2*b[-1]
    draws = [(0, b[0], 0), (1, c, 0)] + list(product(a, b, range(1, q+1)))
    N = len(draws)
    for M in (a[-1]*b[-1], 4*a[-1]*b[-1]):
        for d in (0, 1, F(c, 2), c):
            p = r = 0
            for x, y, z in draws:
                u = F(x, a[-1]) if x in a else F(d, M)
                v = M if y == c else y*a[-1]
                w = max(1, z)*a[-1]
                assert u <= 1 and max(v, w) <= M
                p += (u*v-x*y)**2
                r += (u*w-x*z)**2
            budget = F(2*(d*a[-1])**2, N)
            assert r*M*M/N == budget
            assert (p - (c-d)**2)*M*M == (d*a[-1]*b[0])**2


def boundary():
    for t in (F(1, 2), F(1, 4), F(1, 8)):
        u = (t, t, 4, 4)
        p = sum((x*s-a)**2 for x, s, a in zip(u, (2, 4/t, 2, 2), Y))/4
        q = sum((x*s-a)**2 for x, s, a in zip(u, (1, 1, 1, 2), Z))/4
        assert (p, q) == (t*t, t*t/2) and q <= F(1, 8)
    for root in (F(0), F(1, 4), F(1, 2), F(1), F(4), F(8)):
        b = 8*root**2
        d = min(F(4), root)
        price = (4-d)**2/4
        for A in (4, 16, 32):
            u = (d/A, d/A, A, A)
            v = (F(8, A), A, F(8, A), F(8, A))
            w = (F(4, A), F(4, A), F(4, A), F(8, A))
            p = sum((x*s-a)**2 for x, s, a in zip(u, v, Y))/4
            q = sum((x*s-a)**2 for x, s, a in zip(u, w, Z))/4
            assert (p-price)*A**4 == 16*d**2 and q*A**4 == 8*d**2 <= b
            if b == 128 and A == 16:
                assert (p, q) == (F(1, 256), F(1, 512))
        print("b", b, "limiting local and joint prices", price, min(price, F(10, 3)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    exact_faces()
    lines = []
    finite_cap(lines)
    for spec in SPEC:
        census(*spec, lines)
    assert lines == TRANSCRIPT.read_text().splitlines()
    for spec in SPEC + ((2, 2, 2), (3, 3, 3)):
        shrinking_budget(*spec)
    print("local constructions checked for ten alphabets at two caps")
    boundary()
