"""Exact endpoint bounds and a cubic Bernstein certificate for frame reduction."""

from fractions import Fraction as F
from functools import lru_cache
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def q(text):
    """All decimals passed to this function are strings."""
    return F(text)


ROOT_LO = q("1.414213")
ROOT_HI = q("1.414214")
ELL_LO = q(".78539")
ELL_HI = q(".78540")
T = q(".121")
LAM = q("1.39")
E = q(".74") * T
K = q(".60") / T


def round_down(x):
    n = 10**12
    return F((x * n).__floor__(), n)


def round_up(x):
    return -round_down(-x)


@lru_cache(maxsize=None)
def trig(x):
    """Alternating Taylor bounds through degrees 15, 17 and 14, 16."""
    x = F(x)
    assert 0 <= x <= q("1.2")
    sin_lo = sum((-1)**i * x**(2*i+1) / factorial(2*i+1) for i in range(8))
    cos_lo = sum((-1)**i * x**(2*i) / factorial(2*i) for i in range(8))
    return (round_down(sin_lo), round_up(sin_lo + x**17 / factorial(17)),
            round_down(cos_lo), round_up(cos_lo + x**16 / factorial(16)))


def sl(x):
    return trig(q(x))[0]


def su(x):
    return trig(q(x))[1]


def cl(x):
    return trig(q(x))[2]


def cu(x):
    return trig(q(x))[3]


def fl(x):
    return sl(x) + cl(x) - 1


def fu(x):
    return su(x) + cu(x) - 1


def upper_A(x):
    x = q(x)
    upper = x
    if x > q(".4"):
        upper = q(".4") + (cu(".4")**2 - cl(x)**2) / sl(".8")
    return upper - fl(x)


def trig_constants():
    assert ROOT_LO**2 < 2 < ROOT_HI**2
    # atan(1/2) + atan(1/3) = pi/4 by addition of tangents.
    lo = sum(F((-1)**i, n**(2*i+1) * (2*i+1)) for n in (2, 3) for i in range(12))
    hi = lo + sum(F(1, n**25 * 25) for n in (2, 3))
    assert ELL_LO < lo < hi < ELL_HI


def active_constants():
    assert q(".4") + cl(".4") / (2*su(".4")) > 2*ELL_HI
    assert LAM * su(".8") < 1
    assert cu(".8") < sl(".8")
    assert upper_A(".42") / sl(".42")**2 < q(".60")
    assert max(upper_A(".415"), ROOT_HI-1-fl(".415")) < q(".1")
    x = q(".42")
    assert (3*x + x*x) / (6-x*x) + q(".02")**2/sl(".4") < q(".25")
    assert (ROOT_HI-1-fl(x))/sl(x) < q(".25") < fl(".3")
    assert q(".512")*(1+cl(".3")) > 1
    assert 1-q(".512")*q(".295") >= q(".84")
    assert q(".295")*su(x) < T
    assert (ROOT_HI-1-fl(x))/q(".84") < T
    assert (1-q(".1")*ROOT_HI)/ROOT_HI > q(".60")
    for x, b in [(".40", ".63"), (".43", ".64")]:
        assert (1+fl(x))**2/(ROOT_HI+1+fu(x)) > q(b)
    assert 2*T < q(".84")/q(".60")
    assert 1-su(".8") > q(".28") and sl(".4") > F(3, 8)
    assert q(".2") >= (q(".74") - q(".075"))*q(".3")
    assert q(".3")*ROOT_HI/ROOT_LO < q(".4")
    assert (3+F(1, 6))**2 > 10
    assert 1-F(3, 16)/2-F(3, 16)**2/6 >= q(".9")
    assert q(".9")*F(3, 16) > F(1, 6)
    assert F(27, 25) >= 1+F(3, 16)/3
    assert q(".64")*(1+2*T) < q(".84")
    assert sl(".48")**2 > cu(".48")*T + (ROOT_HI-1-fl(".48"))/q(".64")
    assert cl(".48") > q(".886") and su(".48") < q(".462")
    assert q(".886")-q(".462")-T > ROOT_HI/6
    assert (q(".462")+T)/q(".886") < q(".66")
    assert cl(".3")-q(".66")*q(".295") > q("1.66")*q(".295")
    assert 1/ROOT_HI-q(".66")*T > q("1.66")*q(".295")/ROOT_LO
    assert q(".44")*(2+F(7, 6)*T/q(".886")) < 1
    assert q(".44")*ROOT_HI*(1+F(1, 6)) < q(".74")
    print("active vector and collision endpoint bounds passed")


def scalar_certificate():
    cmin, smax = q(".886"), q(".462")
    assert 2*LAM > ROOT_HI/cmin**2
    assert (2*LAM+ROOT_HI)**2 / 4 < q("4.5")
    assert q(".60") - E*T/cmin**2 - q("4.5")*T/K > 0
    assert 1-(smax+T)/cmin - E/(6*cmin**2) - F(9, 6)/K > 0
    assert 1-T/cmin-q("1.024")*q(".295") > 0
    assert (1+4*T)/cmin**2-q("1.2")-q(".512")/smax < 0
    short = 1-q(".60")-(su(".35")/cl(".35"))**2-q(".20")*T-q(".512")*q(".295")
    assert short > 0
    count = 0
    lowest = 1
    for j in range(48):
        lo, hi = F(j, 100), F(j+1, 100)
        s0, s1, c0, c1 = sl(lo), su(hi), cl(hi), cu(lo)
        b = q(".60") if j < 40 else q(".63") if j < 43 else q(".64")
        upper_gap = ROOT_HI-1-fl(lo)
        cap = min(T, upper_gap/q(".84"))
        if j >= 35:
            bracket = 1-b-(s1/c0)**2+((1+2*cap)/c1**2 - 2*b - q(".512")/s0)*cap
            assert bracket > 0, (lo, hi, bracket)
            lowest = min(lowest, bracket)
        u = b - upper_A(hi)/sl(hi)**2
        v = 1-s1/c0-b*c1-E*(s1/c0)**2
        w = (LAM+q(".44")/c1**2+E/c1)*s0**2
        h = (2*LAM*c1+ROOT_HI/c0)**2 * s1**2 / 4
        const = LAM*c0**2
        slope = K-const*c0
        left = max(0, (1-upper_gap/(b*s0**2))/c1) if s0 else 0
        right = 1/c0
        assert 0 <= left < right and slope > 0 and const > 0

        def cubic(t):
            return (u+v*t+w*t*t)*(const+slope*t)-h*t*t*(1-c0*t)

        def derivative(t):
            return ((v+2*w*t)*(const+slope*t)+(u+v*t+w*t*t)*slope
                    -h*t*(2-3*c0*t))

        for i in range(4):
            a = left + (right-left)*i/4
            z = left + (right-left)*(i+1)/4
            coeffs = (cubic(a), cubic(a)+(z-a)*derivative(a)/3,
                      cubic(z)-(z-a)*derivative(z)/3, cubic(z))
            assert min(coeffs) > 0, (lo, hi, a, z, coeffs)
            lowest = min(lowest, *coeffs)
            count += len(coeffs)
    assert count == 768
    print("48 angle intervals and 192 cubic intervals passed")
    print(count, "positive Bernstein coefficients")
    print("lower bound for bracket and coefficients in millionths", (lowest*10**6).__floor__())


def matching_constants():
    assert 5*fl(".37") > 3*(ROOT_HI-1)+q(".2")
    assert (q("1.2")+ROOT_LO)**2 > 4*(1+1/ROOT_LO)
    assert F(3, 4) > F(1, 2)+ELL_HI/6
    assert q(".37")**3/6 < q(".01")
    assert (q(".45")**2-q(".42")**2)/2 > q(".01")
    for m in (F(0), q(".37")):
        assert (q(".42")+m)**2/8 >= m**2/2+m**3/6
    t = q(".619")
    assert (2*t+1)**2 > 5
    assert 1-t - (3-t*t)*q(".25")/2 - q(".25")**2/2 > 0
    for x in (q(".25"), q(".45")):
        assert 2*fl(x)-x > q(".182")
    assert fu(ELL_HI-q(".60")) < q(".17")
    assert (ROOT_HI-1)*q(".45") < q(".187") and fu(".187") < q(".17")
    assert (q(".60")+(1-cl(".45"))*cu("1.2")/sl("1.2"))/2 < q(".32")
    assert 2*fu(q(".625")*q(".45"))-fl(".45") < q(".17")
    assert 2*fu(".32")-fl(".60") < q(".17")
    for x in (q(".45"), q(".573")):
        assert 2*fl(x)-x > q(".191")
    assert fu(ELL_HI-q(".573")) < q(".191")
    assert cl(".573")**2 > cu(".788")
    assert fu(".215") < q(".191")
    assert 2*fu(t*q(".573"))-fl(".573") < q(".191")
    assert 2*(ROOT_LO-1) > ELL_HI
    print("path and even-cycle scalar bounds passed")


def direction(c, s, n):
    assert n > 0 and c*c+s*s == n*n
    return F(c, n), F(s, n)


def plus(a, b):
    c, s = a
    x, y = b
    return c*x-s*y, c*y+s*x


def cost(a):
    assert 0 <= a[1] <= a[0]
    return sum(a)-1


def examples():
    p, q0 = direction(4, 3, 5), direction(40, 9, 41)
    x, y = direction(84, 13, 85), direction(15, 8, 17)
    beta = direction(77, 36, 85)
    assert plus(x, y) == p
    assert plus(beta, beta)[0] > 0 and plus(p, q0)[0] > 0
    assert plus(beta, beta)[1] > plus(p, q0)[1]
    assert cost(beta) == F(28, 85) < F(1172, 3485) < F(6, 17)
    assert cost(q0)+cost(x) == F(1172, 3485) and cost(y) == F(6, 17)
    print("clipped relaxation", cost(beta), "budget", cost(q0)+cost(x), "optimum", cost(y))


def integrate(columns):
    """Identity weight and a shared uniform draw across the two input matrices."""
    flat = [x for column in columns for x in column]
    cuts = sorted({F(0), F(1)} | {abs(x) for x in flat})
    assert cuts[0] == 0 and cuts[-1] == 1
    means = [F(0)] * len(flat)
    loss = F(0)
    for lo, hi in zip(cuts, cuts[1:]):
        for j, x in enumerate(flat):
            z = ((x > 0) - (x < 0)) if abs(x) >= hi else 0
            means[j] += (hi-lo)*z
            loss += (hi-lo)*(z-x)**2
    assert means == flat
    return loss


def three_planes():
    p, q0, r = direction(4, 3, 5), direction(40, 9, 41), direction(12, 5, 13)
    x, y = direction(60, 11, 61), direction(2499, 100, 2501)
    zero = direction(1, 0, 1)
    folds = p, q0, r
    first, second = (p, y, zero), (zero, x, r)
    assert tuple(plus(a, b) for a, b in zip(first, second)) == folds
    budget, answer = F(374, 793), F(5492, 12505)
    # The columns are in disjoint two-row blocks. Zero padding is immaterial.
    assert integrate(first) == answer
    assert integrate([(c, -s) for c, s in second]) == budget
    assert max(map(cost, folds)) < budget < cost(q0)+cost(r)
    contenders = []
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            c, s = folds[j]
            remainder = budget-cost(folds[i])
            assert 0 < remainder < cost(folds[j])
            # f(p-I(y)) = cos(p)*sqrt(2-(1+y)^2) + sin(p)*(1+y) - 1.
            rhs = answer-cost(folds[3-i-j])+1-s*(1+remainder)
            assert rhs > 0
            gap = c*c*(2-(1+remainder)**2)-rhs**2
            assert gap >= 0
            contenders.append((gap, i, j))
    assert [v for v in contenders if v[0] == 0] == [(0, 2, 1)]
    print("three planes", len(contenders), "candidates budget", budget, "optimum", answer)


def shared_secondary():
    c, s = direction(12, 5, 13)
    k, t = direction(399, 40, 401)
    a, b = (c, -s*t, s*k), (F(0), k, t)
    assert sum(x*x for x in a) == sum(x*x for x in b) == 1
    assert sum(x*y for x, y in zip(a, b)) == 0
    d1, d2 = sum(map(abs, a))-1, sum(map(abs, b))-1
    assert d1 < s and d2 < t and max(d1, d2) < ROOT_LO-1
    assert s*s-2*(s*t)**2 > t*t
    representative = tuple(x+s*t*y/k for x, y in zip(a, b))
    assert representative == (c, 0, s/k) and s/k < c
    assert c+s/k-1+t/k == F(2126, 5187) < d1+d2 == F(176, 401)
    print("shared secondary upper bound", c+s/k-1+t/k, "budget", d1+d2)


if __name__ == "__main__":
    trig_constants()
    active_constants()
    scalar_certificate()
    matching_constants()
    examples()
    three_planes()
    shared_secondary()
