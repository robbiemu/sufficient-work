"""Lazy shared uniforms over an append snapshot and a fixed threshold grid."""
from bisect import bisect_right
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
import math

from exact_growth import Bits


def unit_up(x):
    f = float(x)
    return math.nextafter(f,math.inf) if F(f) < x else f


def unit_down(x):
    f = float(x)
    return math.nextafter(f,-math.inf) if F(f) > x else f


def survival(exponent, probability, bits):
    """Outward scaled interval for (1-p)^exponent with exact rational p."""
    unit = 1 << bits
    a = (1-probability)*unit
    low_base, high_base = a.numerator//a.denominator, -(-a.numerator//a.denominator)
    lower = upper = unit
    while exponent:
        if exponent & 1:
            lower = lower*low_base//unit
            upper = -(-upper*high_base//unit)
        exponent >>= 1
        if exponent:
            low_base = low_base*low_base//unit
            high_base = -(-high_base*high_base//unit)
    return lower,upper


def gap(n, probability, rng):
    assert n >= 0 and 0 < probability <= 1
    if probability == 1:
        return 0, 0
    uniform = Bits(rng)
    bits = max(64,4*(n+1).bit_length())
    low,high = 0,n+1
    while high-low > 1:
        mid = (low+high)//2
        test = uniform.compare(*survival(mid,probability,bits),bits)
        if test is None:
            bits += 32
        elif test:
            low = mid
        else:
            high = mid
    return low,uniform.size


def without_old(rank, n, old):
    """Select the zero-based rank of a row absent from sorted old offsets."""
    if not old:
        return rank
    low,high = rank,min(n-1,rank+len(old))
    while low<high:
        mid = (low+high)//2
        if mid-bisect_right(old,mid) >= rank:
            high = mid
        else:
            low = mid+1
    return low


def dyadic_majorant(rate):
    if rate >= 1:
        return F(1)
    assert rate > 0
    exponent = math.frexp(rate)[1]
    proposed = F(2)**(exponent-1)
    return proposed if proposed >= F(rate) else 2*proposed


class Uniform:
    def __init__(self, stream, a, b):
        self.bits = Bits(stream)
        self.a,self.span = a,b-a

    def interval(self, precision):
        self.bits.extend(precision)
        n = 1 << self.bits.size
        pos = self.bits.prefix
        return self.a+self.span*F(pos,n),self.a+self.span*F(pos+1,n)

    def hit(self, dot, origin, tau, lower_weight, upper_weight):
        """Refine the same mark on a narrow comparison using the exact BF16 dot."""
        u0,u1 = self.interval(64)
        if u1 <= F(lower_weight)/F(tau):
            return True
        if u0 > F(upper_weight)/F(tau):
            return False
        threshold_exponent = math.frexp(tau)[1]-1
        assert math.ldexp(1.,threshold_exponent) == tau
        bits = 64
        while True:
            u0,u1 = self.interval(bits)
            digits = 24+(bits*32)//100
            near = Context(prec=digits)
            lo = Context(prec=digits,rounding=ROUND_FLOOR)
            hi = Context(prec=digits,rounding=ROUND_CEILING)
            root = near.sqrt(Decimal(128))
            size = Decimal(1<<266)
            den0 = lo.multiply(size,near.next_minus(root))
            den1 = hi.multiply(size,near.next_plus(root))
            raw = Decimal(int(dot))
            s0 = lo.divide(raw,den1 if dot>=0 else den0)
            s1 = hi.divide(raw,den0 if dot>=0 else den1)
            l2 = near.ln(Decimal(2))
            l0,l1 = near.next_minus(l2),near.next_plus(l2)
            exp = Decimal(threshold_exponent)
            t0 = lo.multiply(exp,l0 if threshold_exponent>=0 else l1)
            t1 = hi.multiply(exp,l1 if threshold_exponent>=0 else l0)
            rhs0 = lo.subtract(lo.subtract(s0,Decimal.from_float(origin)),t1)
            rhs1 = hi.subtract(hi.subtract(s1,Decimal.from_float(origin)),t0)
            upper = hi.divide(Decimal(u1.numerator),Decimal(u1.denominator))
            if near.next_plus(near.ln(upper)) <= rhs0:
                return True
            if u0:
                lower = lo.divide(Decimal(u0.numerator),Decimal(u0.denominator))
                if near.next_minus(near.ln(lower)) > rhs1:
                    return False
            bits += 32


class RegionMarks:
    def __init__(self, start, span):
        self.start,self.span = start,span
        self.t = F(0)
        self.row_mark = {}
        self.gaps = 0
        self.gap_bits = 0

    def take(self, new_t, rng):
        if self.t == new_t:
            return
        assert self.t < new_t <= 1
        p = (new_t-self.t)/(1-self.t)
        old = sorted(self.row_mark)
        free = self.span-len(old)
        rank = 0
        while rank < free:
            step,used = gap(free-rank,p,rng)
            self.gaps += 1
            self.gap_bits += used
            rank += step
            if rank >= free:
                break
            local = without_old(rank,self.span,old)
            assert local not in self.row_mark
            u = Uniform(rng,self.t,new_t)
            # Fix this row's independent stream to 64 bits immediately.
            u.interval(64)
            self.row_mark[local] = u
            yield self.start+local,u
            rank += 1
        self.t = new_t
