"""Independent finite checks for the small-angle review. Python 3.11."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import pairwise, product


def secant(x, y, xx, yy):
    slope = (yy - y) / (xx - x)
    return slope, y + slope * (1 - x)


def original():
    c, s, r = F(12, 13), F(5, 13), F(6, 13)
    b = c + s - 1
    j, high = secant(s*s, c-c*c, 1-r*r, r-r*r)
    k, low = secant(s*s, s-s*s, r*r, r-r*r)
    slope = j + k
    assert c*c + s*s == 1 and s < r < c and s < F(1, 2)
    assert high == b < low and slope == F(91, 198)
    assert j < 1 - 1/(2*c) and k < 1/(2*s) - 1
    assert high + low == b + slope*c*c
    assert c*c - s*s > s
    margin = slope*(c*c-s*s) - b
    assert margin == F(41, 2574)
    print('original secants', j, k, 'ranks', high, low, 'margin', margin)

    # A nonzero correction. The last coordinate gives task two one extra line.
    u = (F(3, 5),) + (F(4, 15),)*9 + (0,)
    v = (F(16, 65),) + (F(21, 65),)*9 + (0,)
    assert sum(x*x for x in u) == sum(x*x for x in v) == 1
    assert sum(x*y for x, y in zip(u, v)) == c
    assert [i for i, x in enumerate(u) if x >= r] == [0]
    beta_cost = v[0] + 3*v[1] - 1
    correction = b - beta_cost
    row_bound = b + slope*(1-u[0]**2-s*s)
    assert correction == F(6, 65) and sum(u)-1 > row_bound > b+correction
    assert sum(v)-1 > beta_cost
    print('opposite endpoint', beta_cost, correction, row_bound)

    tie = [F(x, 13) for x in [6, 11, 3, 1, 1, 1]]
    for frame, count in [([F(1, 3)]*9, 0), (tie, 2), ([F(4, 5), F(3, 5)], 2)]:
        assert sum(x*x for x in frame) == 1
        assert sum(x >= r for x in frame) == count
        assert sum(frame) - 1 >= abs(count - 1)*b
    c, s = F(15, 17), F(8, 17)
    b = c + s - 1
    r = b*c/(c-b)
    assert c*r/(c+r) == b
    assert secant(s*s, s-s*s, r*r, r-r*r)[1] == F(7, 34) < b
    print('empty and overfull selections, threshold tie, conflicting secants passed')


def rounded_loss(means):
    # Share one uniform variate across all coordinates. Integrate on each cell.
    loss = 0
    average = [0]*len(means)
    assert all(0 <= m <= 1 for m in means)
    for lo, hi in pairwise(sorted({0, 1, *means})):
        for i, m in enumerate(means):
            z = int(m >= hi)
            average[i] += (hi-lo)*z
            loss += (hi-lo)*(z-m)**2
    assert average == means
    return loss


def vertices(pairs, support):
    left = (1, F(1, 2), F(1, 2))
    right = (F(1, 2), F(3, 4), F(1, 2))
    floors = [sum(a-a*a for a in scales) for scales in (left, right)]
    assignments = []
    for choices in product((0, 1), repeat=3):
        means = [[], []]
        for (c, s), side, a, b in zip(pairs, choices, left, right):
            assert c*c+s*s == 1
            for task, amplitude in enumerate((a, b)):
                word = (amplitude*c, amplitude*s) if side == task else (amplitude, 0)
                means[task].extend(word)
        # The two tasks may use the same uniform. Marginal cells suffice.
        e1, e2 = [rounded_loss(m)-f for m, f in zip(means, floors)]
        assignments.append((e2, e1))
    for price in [0, F(1, 2), F(2, 3), 1, F(4, 3), 2, 3]:
        actual = min(y + price*x for x, y in assignments)
        predicted = sum(min(a, price*b)*(c+s-1)
                        for (c, s), a, b in zip(pairs, left, right))
        assert actual == predicted
        if price == F(4, 3):
            assert actual == support
    print('assignments', len(assignments), 'floors', *floors, 'support', support)


@dataclass(frozen=True)
class Q:
    """Exact a + b sqrt(3)."""

    a: F
    b: F = F(0)

    def __add__(self, other):
        o = as_q(other)
        return Q(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        o = as_q(other)
        return Q(self.a*o.a + 3*self.b*o.b, self.a*o.b + self.b*o.a)

    __rmul__ = __mul__

    def positive(self):
        if self.a >= 0 and self.b >= 0:
            return self.a + self.b > 0
        if self.a <= 0 and self.b <= 0:
            return False
        return (self.a*self.a - 3*self.b*self.b)*self.a > 0


def as_q(value):
    return value if isinstance(value, Q) else Q(F(value))


def extension():
    c, s = Q(F(0), F(1, 2)), F(1, 2)
    tau = 2 - 2*c
    r = tau*c
    R = r+c-s
    d = c+r
    assert d == s+R == (1-tau)*(1+s)
    assert 2*c*r == 2*(1-s)*(1-R) == (c+s-1)*d
    x = F(11, 100)
    for v in [r-x, s-r, R-s, c-R, d-1, d-2*(1+tau)*r-2*tau*s,
              (R-r)*(c-R)-(r-x)*(c-x), (1-c)*(c-s)-(1-R)*(R-s),
              c*R-x, (c*R-x)*(c*R-x)-s*s*(1-R*R), c-s-tau]:
        assert v.positive()
    for p in range(8):
        for q in range(p, 8):
            for j in range(p+1):
                for k in range(10):
                    left = abs(p-k)+abs(q-k)-(q-p+2*j)
                    assert left == 2*(max(p-k, 0)+max(k-q, 0)-j)

    counts = [0]*4
    for i in range(101):
        t = F(i, 100)
        y, w = 2*t/(1+t*t), (1-t*t)/(1+t*t)
        if (R-y).positive():
            continue
        high = (y-c).positive()
        switch = 1-y if high else F(11, 100)
        for x in [0, switch/2, switch, (switch+r)*F(1, 2), r]:
            A = (r-x)*(c-x) - (0 if high else (y-r)*(c-y))
            B = (y-s)*(y-R)
            C = c*r*y*y - tau*(x+s*w)*(x+s*w)
            assert C-B == (1-tau)*(1-y)*(y-s) - tau*x*x - 2*tau*s*x*w
            take = as_q(x-switch).positive()
            counts[2*high+take] += 1
            assert not as_q((A if take else B)-C).positive()
    assert all(counts)
    print('common space constants and ranks passed, row branch counts', *counts)

    c, s = F(45, 53), F(28, 53)
    x, y = F(3, 40), F(29, 50)
    r = c*s/(1+c)
    R = r+c-s
    assert x < r < s < R < y < c
    assert (1-x*x)*(1-y*y) > (c-x*y)**2
    A = (r-x)*(c-x)-(y-r)*(c-y)
    B = (y-s)*(y-R)
    assert min(A, B) > 0
    print('failed per-axis test', A, B)


original()
common = [(F(12, 13), F(5, 13)), (F(24, 25), F(7, 25))]
vertices(common + [(F(40, 41), F(9, 41))], F(16897, 39975))
extension()
vertices([(F(15, 17), F(8, 17))] + common, F(4, 17)+F(2, 13)+F(3, 25))
