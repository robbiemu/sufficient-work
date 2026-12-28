"""Outward integer upper certificate. Python 3.11, no model or data files."""
from functools import cache
from math import comb


UNIT = 10**10
N, HALF, SAMPLE, LIMIT, STOP = 64, 32, 7, 505, 16
W = tuple(513**i*500**(31-i) for i in range(32))
assert len(W) == HALF and all(a < b for a, b in zip(W, W[1:]))


def ceildiv(a, b):
    return (a+b-1)//b


def mul(x, y):
    return ceildiv(x*y, UNIT)


def es(values, r):
    a = [1]+[0]*r
    for t in values:
        for j in range(r, 0, -1):
            a[j] += t*a[j-1]
    return a[r]


def odds(v, others, s, upper):
    a = v*es(others, s-1)
    b = es(others, s)+a
    return ceildiv(a*UNIT, b) if upper else a*UNIT//b


@cache
def pick_max(i):
    # Given i deletions from this half, at most this chance to take one specified ID.
    return odds(W[-1], W[:31-i], SAMPLE, True)


@cache
def avoid(i, u, s):
    # At most 32-i IDs, u forbidden, at least s drawn.
    assert 0 <= u <= 32-i
    keep = W[i+u:]
    if len(keep) < s:
        return 0
    return ceildiv(UNIT*es(keep, s), es(keep+W[:u], s))


@cache
def positive(i, j, d, s):
    # After taking a row in the first of these two groups, avoid all d neighbors.
    return max(mul(avoid(i+1, t, s-1), avoid(j, d-t, s))
               for t in range(max(0, d-32+j), min(d, 31-i)+1))


def local():
    # F[s][m][D] for at least m edges and maximum degree at most D.
    one = (UNIT,)*N
    F = [[one]*(LIMIT+1)]
    for s in range(1, SAMPLE+1):
        p = odds(W[0], W[1:], s, False)
        levels = [one]
        for m in range(1, LIMIT+1):
            low = ceildiv(2*m, N)
            line = [0]*low
            cur = 0
            for d in range(low, min(m, N-1)+1):
                miss = levels[m-d][d]
                hit = mul(positive(0, 0, d, s), F[s-1][max(0, m-d*d)][d])
                cur = max(cur, hit, ceildiv((UNIT-p)*miss+p*hit, UNIT))
                line.append(cur)
            levels.append(tuple(line+[cur]*(N-len(line))))
        F.append(levels)
    return F[SAMPLE]


TOTAL = es(W, SAMPLE)


@cache
def block(i, u):
    # Omit u central IDs, then i-u balanced distances summing to w.
    # Return least possible w, and upper miss probabilities indexed by w minus that offset.
    k = i-u
    lo = (32+u)*k+comb(k, 2)
    hi = 63*k-comb(k, 2)
    prob = []
    for w in range(lo, hi+1):
        a, r = divmod(w-comb(k, 2), k) if k else (0, 0)
        marks = {a+l+int(l >= k-r) for l in range(k)}
        assert len(marks) == k and sum(marks) == w
        assert not k or 32+u <= min(marks) <= max(marks) <= 63
        wt = [W[h-32] for h in range(32+u, 64) if h not in marks]
        prob.append(ceildiv(UNIT*es(wt, SAMPLE), TOTAL))
    assert all(x >= y for x, y in zip(prob, prob[1:]))
    return lo, prob


@cache
def marked(i, j, need):
    assert 0 <= i <= j and i+j <= STOP
    start, right = block(j, 0)
    best = -1
    for u in range(i+1):
        target = need+i*j-u*(j-i)-32*u-comb(u, 2)
        off, left = block(i, u)
        for index, p in enumerate(left):
            t = max(0, target-off-index-start)
            if t < len(right):
                best = max(best, mul(p, right[t]))
                if not t:
                    break
    return best


def certificate():
    F = local()
    nil = (-1,)*N

    @cache
    def risk(i, j, m):
        assert 0 <= i <= j
        h = i+j
        n = N-h
        tau = m//ceildiv(n, 2)
        mass = marked(i, j, LIMIT-m-h*tau)
        if mass < 0:
            return nil
        low = ceildiv(2*m, n)
        if m == 0 or h == STOP:
            return nil[:low]+tuple(mul(mass, bound) for bound in F[m][low:])
        line = [-1]*low
        cur = -1
        for d in range(low, min(n-1, m)+1):
            bound = mul(mass, F[m][d])
            for x, y in ((i, j), (j, i)) if i != j else ((i, j),):
                skip = risk(min(x+1, y), max(x+1, y), m-d)[d]
                if skip < 0:
                    continue
                take = mul(mass, mul(pick_max(x), positive(x, y, d, SAMPLE)))
                cur = max(cur, min(bound, skip+take))
            line.append(cur)
        return tuple(line+[cur]*(N-len(line)))

    answer = risk(0, 0, LIMIT)[-1]
    print("fixed denominator", UNIT)
    print("complete covers by size", *(max(marked(i, h-i, LIMIT)
                                            for i in range(h//2+1))
                                         for h in range(9, STOP+1)))
    print("local m=505 at D=16 22 32 63", *(F[505][j] for j in (16, 22, 32, 63)))
    print("states", risk.cache_info().currsize, "marked states", marked.cache_info().currsize)
    print("14-probe upper", answer, "times 20", 20*answer)
    assert 0 < 20*answer < UNIT
    # Uniform 14 probes can miss the first nine reversed and displaced rows.
    bad = sum(range(55, 64))
    assert bad >= LIMIT and 20*comb(55, 14) > comb(64, 14)
    print("uniform boundary", bad, comb(55, 14), comb(64, 14))


if __name__ == "__main__":
    assert __debug__
    certificate()
