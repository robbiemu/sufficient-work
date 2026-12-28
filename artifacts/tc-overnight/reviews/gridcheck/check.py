"""Check the specified pair with rational arithmetic. Run under Python 3.11."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions for this check")

q, k, m = 32, 33, 17424
cap, unit = m + 1, 2**160
tau, eta = F(1, 2**60), F(1, 2*unit)
eps, h, value = tau*tau, F(9, 50), F(91, 500)
assert m == 16*k*k and 4*q == 2**7 and k == 3*11
assert (2*cap*unit).bit_length() == 176
assert value + h/10 == F(1, 5)

# Read the illustrated placement directly in exponent order. Signals are
# integer multiples of 1/5 and weights are integer multiples of 1/180.
e0, e1, e2 = (5, 0, 0), (0, 5, 0), (0, 0, 5)
g = (5, 5, 0)
aux = (0, 5, 0)  # right exponents used by the three auxiliary rows


def source(full):
    a, d = (0, 3, -4), (0, 4, 3)
    if not full:
        a, d = d, a
    fs = ([a, d] + [e0]*3 + [(0, 3, 4)]*3 + [(0, 4, -3)]*3
          + [a, d] + [e0]*3 + [(5, -5, 0)]*3 + [e2]*3
          + [a, d] + [e2]*3 + [e0]*5)
    assert len(fs) == q
    rows = [(0, j, f, g, 3 if j < 29 else 1) for j, f in enumerate(fs)]
    rows += [(i, j, e0, e1, 30) for i, j in enumerate(aux, 1)]
    assert len(rows) == len({r[:2] for r in rows}) == 35
    assert sum(r[-1] for r in rows) == 180 and min(r[-1] for r in rows) == 1
    gram = [[F(sum(n*(10*f[u]*f[v]+b[u]*b[v]) for i, _, f, b, n in rows if not i),
               2250) for v in range(3)] for u in range(3)]
    assert gram == [[5, 0, 0], [0, 4, 0], [0, 0, 4]]
    return rows


empty, full = source(False), source(True)
cubic = Counter()
for (i, j, f, b, n), (ip, jp, fp, bp, np) in zip(empty, full, strict=True):
    assert (i, j, b, n) == (ip, jp, bp, np)
    cubic[3*j % k] += F(n*(f[2]-fp[2]), 900)
assert cubic == Counter({0: F(7, 100), 3: F(-7, 100)})
for mode in range(-2, 3):
    diff = Counter()
    for rows, sign in [(empty, 1), (full, -1)]:
        for i, j, f, b, n in rows:
            diff[i, f, b, mode*j % k] += sign*n
    for i, f, b, j in diff:
        assert diff[i, f, b, j] == diff[i, f, b, (j+11) % k]
print("35 atoms per law, 7 bits, min mass 1/180, scaled priced signal Gram diag(5,4,4)")
print("modes -2 through 2 cancel, degree-four difference (7/100)(1 - cos(2*pi/11))")

# Separation, wrong messages, trace deficit and leakage.
assert min(min(2*j % k, -2*j % k) for j in range(1, k)) == 1
assert F(m, k)**2 > 8*q*q and value+eps < 1 and 180 < 2*q*q
assert 4*q*q-2*q*q > F(4, 10)
assert F(1, 180)-eps/(2*q*q-2) > F(1, 360) and 360 < 20**2
for c, a, z, o in product(range(4), range(2), range(3), range(4)):
    rank = c+a+z+o
    missed = 10*m*m*(3-c) + 5*(1-a) + 4*(2-z)
    assert missed-4 == (10*m*m-4)*(3-c) + (1-a) + 4*(5-rank+o)
assert 10*m*m-4 >= 1 and 20*eps < 4 and 2*(20+5) == 50 < 8**2
assert 2*(20*eps+8*tau) < 17*tau
assert 17 < F(4, 5)*22 and 17 < F(3, 5)*29
assert 3*22+4*29 < 5*37 and 37+8+20 == 65
assert 35+5 == 40 < 49 and 45 < 49
assert F(3, 5)-29*tau > F(9, 16) and (40+8*m)*tau < F(1, 16)
assert 7*14*65*cap**2*tau < F(1, 2) < 1-20*tau
print("scalar margins pass for the stochastic argument, rank test and auxiliary conflict")

# Exact signal products in integer grid units. The linked private vector is
# (0, alpha), so the two auxiliary columns are e1 - x/alpha e0 and e0/alpha.
def rounded(rows, x, y):
    def encode(t):
        assert abs(t) < cap
        v = (t*unit+F(1, 2)) // 1
        assert abs(v) <= cap*unit and abs(F(v, unit)-t) <= eta
        return v

    alpha = [(x*f[1]+y*f[2])/5 for _, _, f, _, _ in rows[:q]]
    assert all(alpha[j] > F(12, 25) for j in aux)
    xp, yp = encode(x), encode(y)
    private = [(encode(F(f[0], 5)), encode(a))
               for (_, _, f, _, _), a in zip(rows[:q], alpha, strict=True)]
    links = {j: (encode(-x/alpha[j]), encode(1/alpha[j])) for j in aux}
    loss = [0, 0]
    for i, j, f, b, n in rows:
        for slot, ((u, v), target) in enumerate(((private[j], f), ((unit, xp), b))):
            if i:
                l, r = links[j]
                pred = (l*u+r*v, unit*u, 0)
            else:
                pred = (unit*u, xp*v, yp*v)
            loss[slot] += n*sum((5*t-unit**2*s)**2 for t, s in zip(pred, target, strict=True))
    return tuple(F(d, 180*25*unit**4) for d in loss)


ratio = F(1, 3)-F(1, 2**130)
x, y = (1-ratio**2)/(1+ratio**2), 2*ratio/(1+ratio**2)
assert x*x+y*y == 1 and x > F(4, 5) and y > 0
first, second = rounded(empty, x, y)
tags = 3*(2*(m+1)*eta+2*eta**2)**2
assert first+tags < value+eps/2 and second < h
assert rounded(full, F(1), F(0))[1] == 0

# An independent bound allows every entry of both product factors to
# change by eta. Frobenius submultiplicativity gives this on each atom.
assert 45*35 < 40**2
delta = 40*(2*cap*eta+eta**2)
drift = 4*delta+delta**2
slack = h-y*y/2
# The omitted unit vector has coordinates (0, -y, x) in signal space.
for slot, target in ((2, value + slack/10), (3, h - slack)):
    assert all(sum(c*c for c in r[slot]) <= 50 for r in empty)
    miss = sum(r[-1]*(x*r[slot][2]-y*r[slot][1])**2 for r in empty if not r[0])
    assert miss/(25*180) == target
assert F(1, 2**131) < slack < F(1, 2**130)
assert drift < F(1, 2**138) and drift < slack and slack/10+drift < eps/2
print("cap 17425, step 2^-160, 176 bits per entry, full witness D2 = 0")
print("empty D1 < 91/500 + 2^-121 and D2 < 9/50 by two rounding checks")
print("unrounded second slack > 2^-131, each loss changes by < 2^-138")
