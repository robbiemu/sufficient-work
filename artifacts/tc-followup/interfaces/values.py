"""Price-only table, fixed-size address. The second gain vector is unordered."""
from functools import cache
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"codec"))
import codec as c


def tail(top, r, a, fixed):
    """Words with r free sorted digits >=a, optionally followed by a fixed top.

    Returns count, sum of digits, sum of first digits. The first digit
    is the fixed maximum if the free prefix has length zero.
    """
    if a > top:
        return 0, 0, 0
    assert r >= 0 and (r or fixed)
    count = comb(top-a+r, r)
    sums = count*r*(a+top)//2 + fixed*top*count
    mins = a*count + comb(top-a+r, r+1)
    return count, sums, mins


class Ordered(c.Coder):
    """Same enclosing cells and mass, sorted vectors in lexicographic order."""

    def __init__(self, table):
        self.g, self.n, self.hlo = table.g, table.n, table.hlo
        self.origin, self.square = table.origin, table.square
        self.laws, self.bounds = table.laws, table.bounds
        self.blocks = [0]
        for rule in self.laws:
            self.blocks.append(self.blocks[-1]+self.bin_mass(rule, rule.end+1))
        self.radix = self.blocks[-1]//c.UNIT

    def bin_mass(self, rule, stop):
        fixed = int(rule.start > 0)
        count, total, small = tail(self.n-1, self.g-fixed, 0, fixed)
        steps = stop-rule.start
        return rule.mass(steps*count, steps*(rule.start+stop-1)*count//2,
                         steps*total, steps*small)

    def traverse(self, code=None, vector=None):
        assert (code is None) != (vector is None)
        decode = code is not None
        top = self.n-1
        if decode:
            assert 0 <= code < self.radix
            at = (code+1)*c.UNIT-1
            i = c.locate(0, len(self.laws)-1, at, self.blocks.__getitem__)
        else:
            assert len(vector) == self.g and list(vector) == sorted(vector)
            shift = max(0, vector[-1]-top)
            assert vector[0] >= shift
            i = next(j for j,r in enumerate(self.laws) if r.start <= shift <= r.end)
        rule, base = self.laws[i], self.blocks[i]
        if decode:
            shift = c.locate(rule.start, rule.end, at-base, lambda s:self.bin_mass(rule,s))
        base += self.bin_mass(rule, shift)
        fixed = int(shift > 0)
        result, low = [], 0
        for h in range(self.g-fixed, 0, -1):
            subtotal = sum(result)
            def suffix(a):
                size, total, small = tail(top, h, a, fixed)
                return rule.mass(size, size*shift, size*subtotal+total,
                                 size*result[0] if result else small)
            largest = suffix(low)
            def before(a):
                return largest-suffix(a)
            if decode:
                d = c.locate(low, top, at-base, before)
            else:
                d = vector[len(result)]-shift
                assert low <= d <= top
            base += before(d)
            result.append(d)
            low = d
        if fixed:
            result.append(top)
        mass = rule.mass(1, shift, sum(result), result[0])
        assert mass >= c.UNIT
        return shift, result, base//c.UNIT, (base+mass)//c.UNIT


@cache
def second():
    return Ordered(c.model(1))


def canonical(pair):
    order = sorted(range(len(pair[1][1])), key=lambda i:(pair[1][1][i],pair[0][1][i]))
    return tuple((k, [v[i] for i in order]) for k,v in pair)


BITS = 15559


def encode(pair):
    first, other = canonical(pair)
    address = c.model(0).pack(*first)*second().radix + second().pack(*other)
    assert 0 <= address < 1 << BITS
    return address


def decode(address):
    if type(address) is not int or not 0 <= address < c.model(0).radix*second().radix:
        raise ValueError("invalid price address")
    a, b = divmod(address, second().radix)
    return c.model(0).unpack(a), second().unpack(b)
