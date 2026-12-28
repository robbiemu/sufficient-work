"""Exact finite laws for the averaged-product audit. Run with python3.11 -B."""

from fractions import Fraction as F
from math import ceil, floor


def tr(a):
    return [list(row) for row in zip(*a, strict=True)]


def mul(a, *others):
    for b in others:
        cols = tr(b)
        a = [[sum(x*y for x, y in zip(row, col, strict=True))
              for col in cols] for row in a]
    return a


def join(a, b):
    return [x + y for x, y in zip(a, b, strict=True)]


def times(q, a):
    return [[q*x for x in row] for row in a]


def zero(m, n):
    return [[0]*n for _ in range(m)]


def diag(*items):
    return [[x*int(i == j) for j in range(len(items))] for i, x in enumerate(items)]


def eye(n):
    return diag(*([1]*n))


def turn(m):
    a = eye(m)
    a[0][:2] = [F(3, 5), F(4, 5)]
    a[1][:2] = [F(-4, 5), F(3, 5)]
    return a


def rank(a):
    rows = [list(map(F, row)) for row in a]
    r = 0
    for j in range(len(a[0])):
        i = next((i for i in range(r, len(a)) if rows[i][j]), None)
        if i is None:
            continue
        rows[i], rows[r] = rows[r], rows[i]
        for i in range(r+1, len(a)):
            if rows[i][j]:
                q = rows[i][j] / rows[r][j]
                rows[i] = [x-q*y for x, y in zip(rows[i], rows[r], strict=True)]
        r += 1
    return r


def mean(law):
    a = law[0][1]
    return [[sum(p*b[i][j] for p, b in law) for j in range(len(row))]
            for i, row in enumerate(a)]


def rnd(x, t):
    return int(x > t) - int(-x > t)


def draws(values, sample):
    # One shared uniform threshold, with all breakpoints integrated exactly.
    cuts = sorted({F(0), F(1)} | {abs(x) for row in values for x in row})
    assert cuts[-1] == 1
    return [(F(b-a, 2), *sample(bit, F(a+b, 2))) for bit in (0, 1)
            for a, b in zip(cuts, cuts[1:])]


def check_mode(a, b, l, r, g, x, y, law, target=None):
    assert mul(l, tr(l)) == eye(len(l)) and mul(r, tr(r)) == eye(len(r))
    assert rank(g) == len(g) == len(g[0])
    assert mul(l, a, g) == x and mul(g, y) == mul(b, tr(r))
    assert sum(p for p, _, _ in law) == 1 and all(p > 0 for p, _, _ in law)
    for idx, center in ((1, x), (2, y)):
        assert mean([(atom[0], atom[idx]) for atom in law]) == center
        for atom in law:
            for row, sampled in zip(center, atom[idx], strict=True):
                for z, v in zip(row, sampled, strict=True):
                    assert -1 <= z <= 1 and v in (floor(z), ceil(z))
    products = [(p, mul(u, v)) for p, u, v in law]
    assert target is None or all(z == target for _, z in products)
    return [(p, mul(tr(l), z, r)) for p, z in products]


def losses(c, law):
    assert sum(p for p, _ in law) == 1 and mean(law) == c
    n = len(c[0]) // 2
    return tuple(sum(p*(w[i][j]-c[i][j])**2 for p, w in law
                     for i in range(len(c)) for j in range(start, start+n))
                 for start in (0, n))


def small(slope):
    m = 2 if slope else 3
    half = F(1, 2)
    a = diag(half, half) if slope else diag(half, half, 0)
    c1 = [[F(1, 4)], [0]] if slope else diag(F(1, 4), F(1, 8)) + [[0, 0]]
    c2 = mul(tr(turn(m)), c1 if slope else diag(F(1, 4), F(1, 6)) + [[0, 0]])
    c = join(c1, c2)
    n = len(c[0])
    b = times(2, c[:2]) + ([] if slope else [[4, -8, 3, 12]])
    assert mul(a, b) == c
    if not slope:
        assert rank(a) < m and rank(b) < n
    law = []
    for active, l in enumerate((eye(m), turn(m))):
        g = tr(l) if slope else mul(tr(l), diag(1, 1, 12))
        t = mul(l, c)
        y = times(2, t[:2]) + times(F(1, 12), b[2:])

        def sample(bit, threshold):
            task = active if bit else 1-active
            v = [[rnd(4*z, threshold) if j//(n//2) == task else 0
                  for j, z in enumerate(row)] for row in t[:2]]
            v += [[rnd(z, threshold) for z in row] for row in y[2:]]
            return times(2*bit, a), v

        atoms = draws(times(4, t[:2]) + y[2:], sample)
        outputs = check_mode(a, b, l, eye(n), g, a, y, atoms)
        assert mean(outputs) == join(times(2*(1-active), c1), times(2*active, c2))
        law.extend((p/2, w) for p, w in outputs)
    d = losses(c, law)
    if slope:
        assert d == (F(3, 16),)*2
        # The last left basis aligns u2. Recover the conditional endpoint.
        atoms = draws(t, lambda bit, z: (eye(2), [[rnd(v, z) for v in row] for row in t]))
        outputs = check_mode(a, b, l, eye(n), times(2, tr(l)), eye(2), t, atoms)
        endpoint = losses(c, outputs)
        assert endpoint == (sum(abs(row[0]) for row in t)-F(1, 16), d[1])
        assert endpoint[0] == F(23, 80)
        print(f"Slope example. Conditional endpoint {endpoint[0]}, {endpoint[1]}.")
    else:
        assert d == (F(19, 64), F(47, 144))
    print(f"Small products. Width {m}, bits {2*m*(m+n)} + 1, losses {d[0]}, {d[1]}.")


def lift(t, h, target=None, bit=None, threshold=None):
    cols, y = [], []
    m, n = len(t), len(t[0])
    for i, row in enumerate(t):
        def put(weight, inputs):
            cols.append([weight*int(a == i) for a in range(m)])
            y.append(inputs)

        for _ in range(4):
            if bit is None:
                put(F(1, 2), [F(x, 2) for x in row])
            else:
                put(bit, [(1-bit)*rnd(x, threshold) for x in row])
        for layer in range(1, h+1):
            for sign in (1, -1):
                for j in (0, 1):
                    if bit is None:
                        put(F(1, 2), [F(sign, 2)]*n)
                    else:
                        put(int(j == bit), [sign*int((j == bit) == (sign*v >= layer))
                                            for v in target[i]])
    return tr(cols + zero(n, m)), y + eye(n)


def wide(h):
    m, n = 3, 4
    stripe = 4*(1+h)
    k = m*stripe+n
    p, q = diag(1, 0, 0), diag(0, 1, 0)
    v = mul(tr(turn(3)), p, turn(3))
    modes = [(F(2, 3), eye(3), p, q), (F(1, 3), turn(3), v, v)]
    s1, s2 = [mean([(atom[0], atom[i]) for atom in modes]) for i in (2, 3)]
    assert mul(s1, s2) != mul(s2, s1)
    q1, q2 = eye(2) + [[0, 0]], turn(2) + [[0, 0]]
    c = join(mul(s1, q1), mul(s2, q2))
    a = join(eye(m), zero(m, k-m))
    b = c + zero(k-m-n, n) + eye(n)
    assert mul(a, b) == c and (rank(a), rank(b), rank(c)) == (3, 4, 2)
    law = []
    for prob, l, p1, p2 in modes:
        assert mul(p1, p2) == mul(p2, p1)
        r = join(mul(l, q1)[:2], zero(2, 2)) + join(zero(2, 2), times(-1, mul(l, q2)[:2]))
        w = join(mul(p1, q1), mul(p2, q2))
        z, t = [mul(l, mat, tr(r)) for mat in (w, c)]
        x, y = lift(t, h)
        # Complete the gauge by killing Y on all nonpivot middle rows.
        g = mul(tr(l), x)
        g += [row + [-u for u in y[j]] for j, row in enumerate(eye(k-n)) if j % stripe]
        g += join(zero(n, k-n), tr(r))
        shifts = (0,) if h == 1 else (-1, 1)
        for shift in shifts:
            target = [[u + shift for u in row] for row in z]
            atoms = draws(t, lambda bit, u: lift(t, h, target, bit, u))
            outputs = check_mode(a, b, l, r, g, x, y, atoms, target)
            law.extend((prob*p/len(shifts), mat) for p, mat in outputs)
    d = losses(c, law)
    extra = 0 if h == 1 else 6
    assert d == (F(64, 225)+extra, F(4, 25)+extra)
    print(f"Lift H = {h}. Width {k}, bits {2*k*(m+n)} + 1, losses {d[0]}, {d[1]}.")


def lines():
    p = diag(1, 0)
    skew = mul(tr(turn(2)), p, turn(2))
    for q in (p, diag(0, 1), skew):
        allowed = {(a, b) for a in (0, 1) for b in (0, 1)
                   if mul(times(a, p), times(b, q)) == mul(times(b, q), times(a, p))}
        totals = {(0, 0)}
        for _ in range(10):
            totals = {(u+a, v+b) for u, v in totals for a, b in allowed}
        assert totals == {(u, v) for u in range(11) for v in range(11)
                          if q != skew or u+v <= 10}
    print("Ten equal weights. Coincident and perpendicular lines admit 121 pairs, oblique 66.")


if __name__ == "__main__":
    small(True)
    small(False)
    wide(1)
    wide(2)
    lines()
