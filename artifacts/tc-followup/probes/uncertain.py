"""Joint box support for a supplied pair and an uncertain orthogonal block."""
from collections import Counter
from fractions import Fraction as Q
import screen as ar
import checked_screen as safe
from diagnostic import root_bound


def up(x):
    return root_bound(x,upper=True)


def grouped(diag,c,d,s,z):
    """Upper bound the absolute off-diagonal penalty in the candidate block.

    Both orders of each pair are included. Centered coefficients take four
    possible pairs. Subtract the true diagonal, never the rounded one.
    """
    radii,squares = Counter(),Counter()
    for n,p,q,i,j in zip(diag,c,d,s,z,strict=True):
        key = (p,q,i,j)
        radii[key] += up(n)
        squares[key] += n
    value = Q()
    for a,r in radii.items():
        for b,t in radii.items():
            v = a[2]*b[2]-ar.K*a[3]*b[3]
            value += abs(v)*(r*t-(squares[a] if a==b else 0))
    return value


def combined(hidden,visible_n,visible_diag,first,second,triple):
    """Receive O(F)-O(P), the P diagonals and the visible update moments.

    The caller forms the observation difference exactly. It is for proposing
    and centering the bound. The two errors are paid on F and P separately.
    """
    e = hidden.e
    n,qdiag = safe.vector(visible_n),safe.vector(visible_diag)
    if len(n)!=64 or len(qdiag)!=4 or min(n+qdiag)<0 or not e>0:
        raise ValueError("need nonnegative visible diagonals and positive allowance")
    first,second = safe.ids(first),safe.ids(second)
    c,d = ar.weights(first,second)
    v = safe.moments(triple,c==d)
    if not hidden.ok:
        return dict(state="unknown",reason="inconsistent center")
    _,lam = hidden.exact(c,d,v)
    z = tuple(a-b for a,b in zip(c,d,strict=True))
    rows = [i for i,r in enumerate(z) if r]
    lengths = {i:max(hidden.hi[i],Q(1,ar.ROUND)) for i in rows}
    total = sum(lengths.values())
    mu = {i:Q(ar.ceil(ar.ROUND*total/w),ar.ROUND) for i,w in lengths.items()}
    assert sum(1/v for v in mu.values())<=1
    t = ar.combine(z,hidden.w)
    hv = hidden.n+tuple(hidden.g[j][j] for j in range(4))
    pv = n+qdiag
    fb = tuple(a+b for a,b in zip(hv,pv,strict=True))

    def err(i,j):
        return e*(up(fb[i]*fb[j])+up(pv[i]*pv[j]))

    trial = list(dict.fromkeys([max(Q(501,1000),min(Q(1999,1000),lam)),Q(1)]))
    bounds = []
    for r in trial:
        a,b = 1-ar.RHO*r,1-ar.RHO/r
        s = tuple(a*x+b*y for x,y in zip(c,d,strict=True))
        u = ar.combine(s,hidden.w)
        # L evaluated on F-P, plus J on P.
        val = (a*a-ar.K)*v[0]+(b*b-ar.K)*v[1]+2*(a*b+ar.K)*v[2]
        full = Q()
        entry = e*grouped(n,c,d,s,z)
        aggregate = e*(abs(a*a-ar.K)*v[0]+abs(b*b-ar.K)*v[1]+2*abs(a*b+ar.K)*up(v[0]*v[1]))
        for i in range(64):
            l = -ar.K*mu.get(i,0)
            val += l*hidden.n[i]
            full += e*abs(l)*fb[i]
            entry += e*abs(s[i]**2-ar.K*z[i]**2-l)*n[i]
            aggregate += e*abs(l)*n[i]
            for j in range(4):
                w = 2*(s[i]*u[j]+ar.K*(mu.get(i,0)*hidden.w[i][j]-z[i]*t[j]))
                val += w*hidden.d[i][j]
                full += abs(w)*err(i,64+j)
        for j in range(4):
            for k in range(4):
                w = -u[j]*u[k]+ar.K*(t[j]*t[k]-sum(
                    mu[i]*hidden.w[i][j]*hidden.w[i][k] for i in rows))
                val += w*hidden.g[j][k]
                full += abs(w)*err(64+j,64+k)
        base = hidden.support(c,d,r,v)
        assert max(val-full-entry,val-full-aggregate)<=base<=val
        bounds.append(dict(lam=str(r),center=str(val),common=str(full),entry=str(entry),
                           aggregate=str(aggregate),source=str(base)))
    flags = {k:any(Q(z["center"])>Q(z["common"])+Q(z[k]) for z in bounds)
             for k in ("entry","aggregate")}
    return dict(state="checked",bounds=bounds,**flags)
