"""Deterministic 15,928-bit codec. Pure Python arbitrary precision throughout."""
from dataclasses import dataclass
from functools import cache
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"reviews/price"))
import packet as pk

D = 32                    # affine denominator
STEP = 256                # baseline tick
T = pk.MASK_TICK          # gain tick
UNIT = D*D*STEP
BITS = 15_928


@dataclass(frozen=True)
class Law:
    start: int
    end: int
    base: int             # UNIT times mass of one point, omitting linear terms
    shift: int
    digits: int
    smallest: int

    def mass(self, count, shifts, sums, minima):
        return self.base*count+self.shift*shifts+self.digits*sums+self.smallest*minima


def lines(bounds, sign, g, origin, h0, n, first):
    # Coefficients of 1, s, sum r and min r for upper (+1) and negative lower (-1).
    for i,j,l,u in bounds:
        a = sign*i
        b = sign*(j-i)
        c = u if sign == 1 else -l
        c -= D*g*(a*origin+b*h0)
        if first:
            yield c-D*T*g*min(0,b)*(n-1), -D*T*g*a, -D*T*a, 0
        else:
            yield c, -D*T*g*a, -D*T*(a+b), D*T*g*max(b,0)


def build(data, g, pairs, bins):
    fields,zlo,zhi,hlo,hhi,k,_ = data
    n = (hhi-hlo)//T+1
    c = (zhi-zlo)//T
    origin = k+zlo+hlo
    bounds = [(i,j,*pk.baseline_bounds(fields,D,i,j)) for i,j in pairs]
    full, inner = n**g, (n-1)**g
    laws = []
    groups = [(0,0)] + [(1+i*c//bins, (i+1)*c//bins) for i in range(bins)]
    for left,right in groups:
        if left > right:
            continue
        if not left:
            count = full
            sr = g*(n-1)*full//2
            mn = 0        # unused
        else:
            count = full-inner
            sr = g*((n-1)*full-(n-2)*inner)//2
            mn = inner

        def total(x):
            return 2*(x[0]*count+x[2]*sr+x[3]*mn)+x[1]*count*(left+right)

        u,v = [min(lines(bounds,sign,g,origin,hlo,n,not left),key=total) for sign in (1,-1)]
        a,b,p,q = [i+j for i,j in zip(u,v,strict=True)]
        laws.append(Law(left,right,UNIT+a,b,p,q))
    return laws, bounds


def digit_count(g, n, s, at_least):
    """Word count, sum of all digits and sum of minima for a tail in minimum order."""
    if s == 0:
        assert at_least == 0
        count = n**g
        return count, g*(n-1)*count//2, 0   # coefficient of minimum is zero
    if at_least == n:
        return 0,0,0
    a = at_least
    u = (n-a)**g
    v = (n-a-1)**g
    return u-v, g*((a+n-1)*u-(a+n-2)*v)//2, a*(u-v)+v


def section(n, low, missing, remaining, first_limit):
    """Count completions with next digit < first_limit and give their digit sum."""
    assert remaining > 0
    ways = sums = 0
    for left in range(1+int(low in missing)):
        for right in range(1+int(n-1 in missing and low != n-1)):
            a = low+left
            b = n-right
            end = min(first_limit,b)
            if a >= end:
                continue
            d = remaining-1
            w = (-1)**(left+right)*(end-a)*(b-a)**d
            ways += w
            sums += w*(a+end-1+d*(a+b-1))//2
    return ways,sums


def locate(lo, hi, address, prefix):
    """Find the unique nonempty interval containing this integer address."""
    while lo < hi:
        mid = (lo+hi+1)//2
        if prefix(mid) <= address:
            lo = mid
        else:
            hi = mid-1
    return lo


class Coder:
    def __init__(self, data, g, pairs, bins=24):
        _,zlo,zhi,hlo,hhi,k,self.square = data
        self.g, self.n = g, 1+(hhi-hlo)//T
        self.hlo, self.origin = hlo, k+zlo+hlo
        self.laws,self.bounds = build(data,g,pairs,bins)
        self.blocks = [0]
        for rule in self.laws:
            self.blocks.append(self.blocks[-1]+self.bin_mass(rule,rule.end+1))
        self.radix = self.blocks[-1]//UNIT
        assert self.radix == pk.conditional_capacity(data,g,D,pairs,bins)

    def bin_mass(self, rule, stop):
        count, digits, mins = digit_count(self.g,self.n,rule.start,0)
        d = stop-rule.start
        return rule.mass(count*d,count*(stop+rule.start-1)*d//2,digits*d,mins*d)

    def first_loss(self, s, r):
        gain = self.g*(self.origin+T*s)+T*sum(r)
        hhi = self.g*self.hlo+T*sum(r)
        hlo = hhi-self.g*T*min(r)
        if s == 0:
            hlo = self.g*self.hlo
            hhi = hlo+T*self.g*(self.n-1)
        l = max(v-D*(i*gain+max((j-i)*hlo,(j-i)*hhi)) for i,j,v,_ in self.bounds)
        u = min(v-D*(i*gain+min((j-i)*hlo,(j-i)*hhi)) for i,j,_,v in self.bounds)
        residue = (self.square-gain)%STEP
        first = residue-STEP*((D*D*residue-l)//UNIT)
        assert D*D*first-UNIT < l <= D*D*first and l <= u
        return first, u//(D*D)

    def traverse(self, code=None, vector=None):
        """Return s, r and the integer block bounds. One direction per invocation."""
        assert (code is None) != (vector is None)
        decode = code is not None
        n, g = self.n, self.g
        if decode:
            assert 0 <= code < self.radix
            # floor(total / UNIT) <= code iff total <= this address
            at = (code+1)*UNIT-1
            i = locate(0,len(self.laws)-1,at,self.blocks.__getitem__)
        else:
            s = max(0,max(vector)-n+1)
            r = [v-s for v in vector]
            assert len(r) == g and min(r) >= 0 and max(r) < n
            i = next(j for j,t in enumerate(self.laws) if t.start <= s <= t.end)
        rule = self.laws[i]
        base = self.blocks[i]
        if decode:
            s = locate(rule.start,rule.end,at-base,lambda a:self.bin_mass(rule,a))
        base += self.bin_mass(rule,s)
        lo = 0
        if s:
            total = self.bin_mass(Law(s,s,rule.base,rule.shift,rule.digits,rule.smallest),s+1)

            def before(a):
                count,digits,mins = digit_count(g,n,s,a)
                return total-rule.mass(count,s*count,digits,mins)

            lo = locate(0,n-1,at-base,before) if decode else min(r)
            base += before(lo)
        missing = {lo,n-1} if s else set()
        sofar = 0
        output = []
        for t in range(g):
            const = rule.mass(1,s,sofar,lo)

            def branch(limit):
                ways,amount = section(n,lo,missing,g-t,limit)
                return const*ways+rule.digits*amount

            digit = locate(lo,n-1,at-base,branch) if decode else r[t]
            base += branch(digit)
            sofar += digit
            missing.discard(digit)
            output.append(digit)
        length = rule.mass(1,s,sofar,lo)
        assert not missing and length >= UNIT
        return s,output,base//UNIT,(base+length)//UNIT

    def pack(self, loss, gains):
        v = []
        for z in gains:
            i,rem = divmod(z-self.origin,T)
            assert rem == 0
            v.append(i)
        s,r,start,end = self.traverse(vector=v)
        first,last = self.first_loss(s,r)
        j,rem = divmod(loss-first,STEP)
        assert rem == 0 and j >= 0 and loss <= last
        assert start <= start+j < end <= self.radix
        return start+j

    def unpack(self, code):
        s,r,start,end = self.traverse(code=code)
        assert start <= code < end
        first,last = self.first_loss(s,r)
        loss = first+STEP*(code-start)
        if loss > last:
            raise ValueError("unused baseline index")
        return loss,[self.origin+(s+x)*T for x in r]


@cache
def model(task):
    assert task in (0,1)
    choices = [(i,j) for i in range(9,23) for j in range(11,18)]
    if task:
        choices = [(D-i,D-j) for i,j in choices]
    return Coder(pk.geometry(task,76),76,choices)


def encode(pair):
    a,b = [model(t).pack(*entry) for t,entry in enumerate(pair)]
    return (a*model(1).radix+b).to_bytes(BITS//8,"big")


def decode(data):
    if len(data) != BITS//8:
        raise ValueError("wrong length")
    code = int.from_bytes(data,"big")
    if code >= model(0).radix*model(1).radix:
        raise ValueError("out of range")
    return tuple(model(t).unpack(j) for t,j in enumerate(divmod(code,model(1).radix)))
