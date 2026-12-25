"""Small exact-arithmetic audit of the template screen and kernel alternatives.

Run python3.11 -B review.py. Standard library only. No file access or subprocesses.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt


GRID, STEPS = 1 << 96, 32
TAU, GAP = F(1, 4), F(1, 96)
ZS = (-F(1, 40), F(0), F(1, 40))


@lru_cache(maxsize=4096)
def exp_minus(x):
    """Enclose exp(-x) on GRID by powers of rational lower/upper bounds."""
    assert x >= 0
    if x >= 96:
        return 0, 1  # exp(1) > 2
    # (1-x/n)^n <= exp(-x) <= (1+x/n)^(-n), n=2^STEPS.
    p, d = x.numerator, x.denominator << STEPS
    lo, hi = GRID * (d-p) // d, -(-GRID * d // (d+p))
    for _ in range(STEPS):
        lo, hi = lo*lo // GRID, -(-hi*hi // GRID)
    assert 0 <= lo <= hi <= GRID
    return lo, hi


def masses(xs):
    mx = max(xs)
    return tuple(zip(*(exp_minus(mx - x) for x in xs), strict=True))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def score_interval(a, b, s):
    # Low classes are 1..N, t=0 and j=N+1. The score is p.q - p_t - q_s.
    p, P = masses(a)
    q, Q = masses(b)
    lp, up, lq, uq = sum(p), sum(P), sum(q), sum(Q)
    lo = F(dot(p, q), up*uq) - F(P[0], lp) - F(Q[s], lq)
    hi = F(dot(P, Q), lp*lq) - F(p[0], up) - F(q[s], uq)
    assert lo <= hi
    return lo, hi


def heads(n):
    # Perturb the coefficients A, B, C independently and jointly on the sphere.
    shifts = [[F(0)]*(3*n)]
    for k, a in product(range(3*n), [-F(1, 4), F(1, 4)]):
        u = [F(0)]*(3*n)
        u[k] = a
        shifts.append(u)
    for m in [4, 9, 16]:
        if m <= 3*n:
            for start in [0, 3*n-m]:
                for sign in [1, -1]:
                    u = [F(0)]*(3*n)
                    for k in range(m):
                        u[start+k] = F((-1)**k * sign, 4*isqrt(m))
                    shifts.append(u)
    for residuals in shifts:
        rows = []
        for i in range(1, n+1):
            da, db, dc = residuals[3*(i-1):3*i]
            rows.append((4-8*i*i+da-i*db+i*i*dc,
                         16*i-F(3*(i%2), i)+db-2*i*dc, -8+dc))
        assert D(rows) == dot(residuals, residuals) <= F(1, 16)
        yield rows


def D(w):
    return sum((a+i*b+i*i*c-4+3*(i%2))**2 +
               (b+2*i*c+F(3*(i%2), i))**2 + (c+8)**2
               for i, (a,b,c) in enumerate(w, 1))


def logits(w, s, z):
    return (F(0),) + tuple(a+s*b+(s*s+z)*c for a,b,c in w) + (F(2),)


def audit(w, s, z, accepts):
    a, b = logits(w, s, z), logits(w, 0, 0)
    lo, hi = score_interval(a, b, s)
    gap = lo-TAU if accepts else TAU-hi
    assert gap > GAP, (w, s, z, lo, hi)
    return gap


def test_bounds():
    seen = queries = 0
    gap = F(1)
    for n in (1, 2, 3, 5, 8):
        for w in heads(n):
            seen += 1
            validation_mass = sum(exp_minus(-a)[1] for a, _, _ in w)
            assert 6*validation_mass < GRID
            for s, z in product(range(1, n+1), ZS):
                queries += 1
                gap = min(gap, audit(w, s, z, s%2))
                # Maximize every nonowner mass. Flip the owner's logit by 3.
                alt = [(a, b+F(3 if i != s or s%2 else -3, s), c)
                       for i, (a,b,c) in enumerate(w, 1)]
                target = logits(alt, s, z)
                tail = [target[i] for i in range(1, n+1) if i != s]
                assert sum(exp_minus(-a)[1] for a in tail) < 2*GRID
                assert F(7, 2) < target[s] if s%2 else target[s] < F(3, 2)
                gap = min(gap, audit(alt, s, z, 1-s%2))
    print('heads', seen, 'queries', queries, 'flips', queries,
          'gap_floor_1e-6', (gap*10**6)//1)


def null_vector(matrix, n):
    """Rational null vector for a full-row-rank matrix with < n rows."""
    assert len(matrix) < n
    rows = [[F(x) for x in row] for row in matrix]
    pivots = []
    for col in range(n):
        i = len(pivots)
        pivot = next((j for j in range(i, len(rows)) if rows[j][col]), None)
        if pivot is None:
            continue
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x/rows[i][col] for x in rows[i]]
        for j, row in enumerate(rows):
            if i != j:
                rows[j] = [x-row[col]*y for x,y in zip(row, rows[i], strict=True)]
        pivots.append(col)
    assert len(pivots) == len(rows)
    free = next(i for i in range(n) if i not in pivots)
    result = [F(0)]*n
    result[free] = 1
    for k, j in enumerate(pivots):
        result[j] = -rows[k][free]
    assert all(dot(row, result) == 0 for row in matrix)
    return result


def trace(w, first, extra):
    """N optional first logits, then extra adaptive scalar probes."""
    n = len(w)
    row_outputs = []
    point = [b for _,b,_ in w]+[c for _,_,c in w]
    if first:
        s,z = first
        for i in range(n):
            row = [F(0)]*(2*n)
            row[i], row[n+i] = s, s*s+z
            row_outputs.append((row, dot(row, point)))
    for k in range(extra):
        previous = row_outputs[-1][1] if row_outputs else 0
        shift = 1 + int(abs(previous)) % 7
        row = [(i+shift)**k for i in range(n)] + [0]*n
        row_outputs.append((row, dot(row, point)))
    return row_outputs


def slope(s, z):
    return s + z/s


def kernel_case(w, first, second, extra):
    n = len(w)
    allowed = list(range(1, n+1, 1) if second else range(2, n+1, 2))
    transcript = trace(w, first, extra)
    # First acceptance fixes all row logits at its slope. Use remaining
    # degrees of freedom to fool extra probes on the restricted subspace.
    r0 = slope(*first) if first else 0
    b, c = (-r0, 1) if first else (1, 0)
    rows = [[b*row[i-1]+c*row[n+i-1] for i in allowed]
            for row,_ in transcript[n if first else 0:]]
    vector = dict(zip(allowed, null_vector(rows, len(allowed)), strict=True))
    i = max(allowed, key=lambda j: abs(vector[j]))
    s,z = second if second else (i, ZS[i%3])
    a = logits(w, s, z)
    delta = (4-a[i]) if second else -3
    scale = F(delta, vector[i]*(s*b+(s*s+z)*c))
    alt = [(x, y+scale*b*vector.get(j, 0), v+scale*c*vector.get(j, 0))
           for j,(x,y,v) in enumerate(w, 1)]
    assert logits(alt, 0, 0) == logits(w, 0, 0)
    assert trace(alt, first, extra) == transcript
    if first:
        assert logits(alt, *first) == logits(w, *first)
    assert logits(alt, s, z)[i] == a[i]+delta
    audit(w, s, z, bool(second))
    audit(alt, s, z, not second)


def test_profiles():
    count = 0
    for n in (2, 3, 5, 8):
        examples = list(heads(n))
        for w in (examples[0], examples[1], examples[-1]):
            first = (1, ZS[0])
            for extra in range(n//2):
                kernel_case(w, None, None, extra)
                kernel_case(w, first, None, extra)
                count += 2
            # Even two distinct z for the same accepted label force 2N.
            for label in range(1, n+1, 2):
                kernel_case(w, first, (label, ZS[-1]), n-1)
                count += 1
    print('adaptive_transcript_collisions', count)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    test_bounds()
    test_profiles()
