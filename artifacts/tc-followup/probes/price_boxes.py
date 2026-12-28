"""Return joint rational lower bounds at one supplied trial.

The caller supplies centers formed from compatible observations and must
establish a feasible instance. For entrywise pricing the three moments must
be contractions of that same visible center. For aggregate pricing they
must have the separate error envelopes in support.md. These assumptions,
measurement precision and both winner sets are external to the decision.
"""
from fractions import Fraction as Q

import checked_screen as safe
from diagnostic import _fraction
import screen as ar
from uncertain import up,grouped


def prices(hidden, visible_n, visible_diag, first, second, triple, *, trial=1):
    """Use exact O(F)-O(P) as the hidden center. Charge F and P separately.

    If state is checked, a strictly positive lower bound for a given price
    certifies the fixed-set angle under that observation contract. A value
    at or below zero is inconclusive. Bounds are exact fractions, including
    on the reporting path. Use a separate check for each proposed scalar.
    """
    if type(hidden) is not safe.Gram or hidden.e<=0:
        raise ValueError("supply a checked Gram with positive error allowance")
    e = hidden.e
    n,q = safe.vector(visible_n),safe.vector(visible_diag)
    if len(n)!=64 or len(q)!=4 or min(n+q)<0:
        raise ValueError("expected nonnegative diagonals of lengths 64 and 4")
    c,d = ar.weights(safe.ids(first),safe.ids(second))
    x,y,h = safe.moments(triple,c==d)
    r = _fraction(trial)
    if not Q(1,2)<r<2:
        raise ValueError("trial must lie strictly between 1/2 and 2")
    if not hidden.ok:
        return dict(state="unknown",reason="inconsistent hidden center")
    # Necessary for compatibility by the triangle inequality. Passing this
    # cheap check does not prove feasibility of all supplied observations.
    for w,m in ((c,x),(d,y)):
        if m>sum(abs(a)*up(b) for a,b in zip(w,n,strict=True))**2:
            raise ValueError("visible moment exceeds its norm budget")
    a,b = 1-ar.RHO*r,1-ar.RHO/r
    s = tuple(a*i+b*j for i,j in zip(c,d,strict=True))
    z = tuple(i-j for i,j in zip(c,d,strict=True))
    u,t = ar.combine(s,hidden.w),ar.combine(z,hidden.w)
    lengths = {i:max(hidden.hi[i],Q(1,ar.ROUND)) for i in range(64) if z[i]}
    total = sum(lengths.values())
    mu = {i:Q(ar.ceil(ar.ROUND*total/w),ar.ROUND) for i,w in lengths.items()}
    assert sum(1/v for v in mu.values())<=1
    hv = hidden.n+tuple(hidden.g[j][j] for j in range(4))
    pv = n+q
    fv = tuple(i+j for i,j in zip(hv,pv,strict=True))

    # Replace each error term in the existing exact-visible support.
    # This difference can have either sign after outward approximation.
    def delta(i,j):
        return up(fv[i]*fv[j])+up(pv[i]*pv[j])-up(hv[i]*hv[j])

    common = hidden.support(c,d,r,(x,y,h))
    entry = grouped(n,c,d,s,z)
    aggregate = abs(a*a-ar.K)*x+abs(b*b-ar.K)*y+2*abs(a*b+ar.K)*up(x*y)
    for i in range(64):
        l = -ar.K*mu.get(i,0)
        common -= e*abs(l)*n[i]
        entry += abs(s[i]**2-ar.K*z[i]**2-l)*n[i]
        aggregate += abs(l)*n[i]
        for j in range(4):
            coeff = 2*(s[i]*u[j]+ar.K*(mu.get(i,0)*hidden.w[i][j]-z[i]*t[j]))
            common -= e*abs(coeff)*delta(i,64+j)
    for j in range(4):
        for k in range(4):
            coeff = -u[j]*u[k]+ar.K*(t[j]*t[k]-sum(
                mu[i]*hidden.w[i][j]*hidden.w[i][k] for i in mu))
            common -= e*abs(coeff)*delta(64+j,64+k)
    assert min(entry,aggregate)>=0
    return dict(state="checked",trial=r,entry=common-e*entry,aggregate=common-e*aggregate)
