"""Query-independent angular words. All boundaries enclosed by integers."""
from functools import lru_cache
from math import isqrt
import rule
from angles import roof, free_test

Q = 1 << 192


@lru_cache(None)
def grid(bits):
    """Cosine enclosure at j*pi/(2*(2**bits)) for j=0,...,2**bits."""
    assert isinstance(bits, int) and 0 <= bits <= 6
    if bits==0:
        return ((Q,Q),(0,0))
    prev = grid(bits-1)
    m = 2**bits
    ans = []
    for j in range(m+1):
        if j%2==0:
            ans.append(prev[j//2])
        else:
            if j<=m//2:
                low,high = prev[j]
            else:
                a,b = prev[m-j]
                low,high = -b,-a
            ans.append((isqrt((Q+low)*Q//2),roof((Q+high)*Q//2)))
    assert all(ans[j][0]>ans[j+1][1] for j in range(m))
    return tuple(ans)


def encode(d,r,bits):
    """Put an internal boundary in the bin on its right. Fail closed if unresolved."""
    assert d>0 and r>=0
    C = grid(bits)
    lo,hi = 0,1<<bits
    if r==d and bits:
        return hi//2
    while hi>lo+1:
        j = (lo+hi)//2
        c,e = C[j]
        if d*Q*Q < (d+r)*c*c:
            lo = j
        elif d*Q*Q > (d+r)*e*e:
            hi = j
        else:
            raise ArithmeticError('boundary requires finer decision or full completion')
    return lo


def upper(a,d,vv,C,j):
    """Upper tick for (a/sqrt(d))*cos(t) + sqrt(vv)*sin(t) on cell j."""
    def at(i):
        p = rule.ceil_ratio(a*Q,d)
        c = C[i][1 if p>=0 else 0]
        s = C[-1-i][1]
        num = p*c+roof(vv*Q*Q)*s
        return -(-num//(Q*Q))
    if a<=0:
        return at(j+1)
    if vv*d*C[j][1]**2 < a*a*C[-1-j][0]**2:
        return at(j)
    if vv*d*C[j+1][0]**2 > a*a*C[-2-j][1]**2:
        return at(j+1)
    return roof((vv*d+a*a+d-1)//d)


def bound(d,C,j):
    """Squared length in Gram ticks, None for infinity."""
    c = C[j+1][0]
    return -((-d*C[-2-j][1]**2)//(c*c)) if c else None


class Bins(rule.Pilot):
    """Same search as Pilot, using angular key and length upper bounds."""

    def __init__(self, gram, visible, vv, bits, codes):
        super().__init__(gram,visible,vv,'free')
        C = grid(bits)
        assert len(codes)==64
        for i,(a,d) in enumerate(visible):
            j = codes[i]
            assert 0 <= j < len(C)-1
            self.lo[i] = rule.rankkey(-upper(-a,d,vv,C,j),i)
            self.hi[i] = rule.rankkey(upper(a,d,vv,C,j),i)
            self.rr[i] = bound(d,C,j)
        self.path = sorted(rule.top(self.hi),key=lambda i:i not in self.S)
        self.direct = rule.top(self.hi)
        self.bits,self.codes = bits,codes

    def buy(self,i,reply):
        super().buy(i,reply)
        d,r = self.gram[i][i],self.h[i][i]
        assert encode(d,r,self.bits)==self.codes[i]
        assert self.rr[i] is None or self.rr[i]>=r

    def angle(self,F):
        tail = [i for i in rule.IDS if self.h[i][i] is None and self.rr[i] is None]
        if not tail:
            # Finite upper bounds. The common group's lower bound is relaxed to 0.
            self.mode = 'cap'
            try:
                return super().angle(F)
            finally:
                self.mode = 'free'
        if self.xx<=0:
            return 0
        if F==self.S:
            return 2
        delta = self.S^F
        if any(i in delta for i in tail):
            return 0
        vis, _, hd = self.dots(F)
        W = sum(roof(self.rr[i]) for i in delta if self.h[i][i] is None)
        return 2 if vis[1]>0 and free_test(*vis,hd,W) else 0
