"""Independent exact checks for the 30-probe recall bound."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import comb, isqrt


lam, d, f = Q(3, 50), Q(23, 25), Q(27163, 29375)
if not __debug__:
    raise RuntimeError("enable assertions")
assert 0 < lam < Q(1, 2) and 0 < f < 1
assert (1-lam)*f + lam*d*d == d and 0 < d < 1


def miss(m, r, count):
    return Q(comb(m-r, count), comb(m, count))


def verify_splits(k, n, r, b):
    pairs = {s: (miss(k, r, s), miss(n, r, b-s))
             for s in range(max(0, b-n), min(b, k)+1)}
    q, best = min((1-(1-x)*(1-y), s) for s, (x, y) in pairs.items())
    x0, y0 = pairs[best]
    # Check every corner for the normalized masses U, V, UV.
    corners = list(product((1, 1/d), (1, 1/d), (0, 1/(lam*d*d))))
    def mass(x, y, a, c, e):
        return a*x + c*y - e*x*y
    assert min(mass(x0, y0, *h) for h in corners) > 0
    margin, other = min((mass(x, y, *h)-mass(x0, y0, *h), s)
                        for s, (x, y) in pairs.items() if s != best for h in corners)
    assert margin > 0 and max(x0, y0) < d
    print("shape", k, n, r, b, "best", best, b-best, "risk", q,
          "least slack", margin, "at", other)
    return x0, y0, q


def finite():
    x, y, q = verify_splits(16, 48, 5, 30)
    alpha = Q(1, 20)
    assert (x, y, q, alpha/q) == (Q(1, 78), Q(65, 1692), Q(6697, 131976),
                                  Q(32994, 33485))
    assert 1-(1-miss(16, 5, 9))*(1-y) < alpha
    # Group all outsider prefixes by the rank of their greatest member.
    ranks = {i: Q(comb(48-i, 21), comb(48, 22)) for i in range(1, 28)}
    assert sum(ranks.values()) == 1
    a = miss(16, 5, 7)
    coef = sum(p * (3*(1-a)*Q(5, 26) if i > 5 else -a*Q(5, 9))
               for i, p in ranks.items())
    assert coef == Q(6455, 1055808)
    eta = coef/3**65535
    assert alpha < q-eta
    gain = alpha/(q-eta)-alpha/q
    assert 8571 < gain*10**31273 < 8573
    L = 3269
    assert 2*64 + 10*(2*L+1) == 65518 < 65536
    eps = 2*f**(L+1)/(1+f)
    width = ((1-eps)*alpha+eps)/q - alpha/q
    assert 1283 < width*10**113 < 1284
    print("strict gain in (8.571,8.573)e-31270 and upper error in (1.283,1.284)e-110")


def decoder():
    D, M = 2**22, 65536
    delta, ell = D//128, D//64
    rows = [2*i + delta*(i <= 16) for i in range(1, 65)]
    assert min(rows[:16]) > max(rows[16:])
    fixed_tail = 0
    for a in rows:
        remainder = D**2-a*a-(a//2)**2-2*(ell**2+delta**2)-1
        z = remainder-isqrt(remainder)**2
        assert a % 2 == 0 and 0 <= z < 2**23
        fixed_tail = max(fixed_tail, z)
    assert (1+4+1024**2+5*2**18-5)*4 == 9*1024**2
    assert 9*M**2 < 2**36 and 256*max(rows)+3*M < 2**24
    # Conservative slot counts, including every unused binary padding position.
    def slots(value):
        return value.bit_length() + value.bit_length()//2
    assert 2+1+(1+slots(2**36-9))+1+slots(fixed_tail)+2+1 <= 100
    assert 3+slots(5*2**18-5) <= 100
    g = (1-Q(1, 2**24))**220
    head = sorted(Q(a*a, a*a+delta*delta) for a in rows)
    assert g*M > M-1 and all(g*g*y > x for x, y in zip(head, head[1:]))
    print("64 row completions and binary32 head and full order margins pass")


def pi(j):
    return (1-f)*f**abs(j)/(1+f)


def coeff(h):
    return Q(comb(2*h-2, h-1), h)*lam**(h-1)*(1-lam)**h


def up(j, u):
    # Sum the tail exactly via A(f). For j<0 the first -2j ratios cap at one.
    c = d
    if j < 0:
        c = d*f**(2*j) + sum(coeff(h)*(1-f**(h+2*j)) for h in range(1, 1-2*j))
    assert d <= c <= 1 and u > j
    return coeff(u-j)*min(1, pi(u)/pi(j))/c


def source(u, v, x, y, step):
    both = sum(pi(j)*step(j, u)*step(-j, -v) for j in range(v+1, u))
    return x*pi(v)*step(v, u) + y*pi(u)*step(-u, -v) - x*y*both


@cache
def replies(side, j, m):
    """Generate the first m labelled replies by overwriting later marks."""
    direction = 1-2*side
    future = defaultdict(Q)
    tail = Q(1)
    for t in range(j+direction, 2*direction, direction):
        p = up(direction*j, direction*t)
        tail -= p
        for keys, mass in replies(side, t, m).items():
            future[keys] += p*mass
    assert tail > 0
    future[tuple(direction*50+i for i in range(m))] += tail
    out = defaultdict(Q)
    for keys, mass in future.items():
        for marks in permutations(range(5), 2):
            row = list(keys)
            for rank, i in enumerate(marks):
                if i < m:
                    row[i] = 4*j + 2*side + rank
            out[tuple(row)] += mass/20
    assert sum(out.values()) == 1
    return out


def toy():
    x, y, q = verify_splits(5, 5, 2, 6)
    assert x == y == Q(1, 10) and q == Q(19, 100)
    assert source(1, -1, x, y, lambda j, u: int(u == j+1)) == -x*y*pi(0)
    # Interior replies on both sides force both starts inside [-1, 1].
    totals = [Q(0), Q(0)]
    for s in range(1, 6):
        bad, scaled = defaultdict(Q), defaultdict(Q)
        for u in range(-1, 2):
            for v in range(-1, u+1):
                weight = pi(u) if u == v else source(u, v, x, y, up)
                assert weight > 0
                target = bad if u == v else scaled
                for ins, p in replies(0, u, s).items():
                    if min(ins) > 7:
                        continue
                    for outs, z in replies(1, v, 6-s).items():
                        if -4 <= max(outs) < min(ins):
                            target[ins, outs] += weight*p*z
        assert scaled and all(bad.get(k, 0) >= w for k, w in scaled.items())
        assert (bad == scaled) == (s == 3)
        print("clean interior atoms at split", s, 6-s, "bad", len(bad), "perfect", len(scaled))
        # Probe ID 0 on both sides. Stop on a reserve or choose the final split
        # from the numerical gap, probe the next labels and release only if clean.
        for index, law in enumerate((bad, scaled)):
            totals[index] += sum(w for (i, o), w in law.items()
                                 if i[0] <= 7 and o[0] >= -4 and s == 2+(i[0]-o[0])%3)
    assert totals[0] > totals[1] > 0
    print("adaptive release under bad prior exceeds q times perfect release")


if __name__ == "__main__":
    finite()
    decoder()
    toy()
