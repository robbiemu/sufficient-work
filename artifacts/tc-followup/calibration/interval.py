"""Small-Gram primal and dual certificates. The replay uses integer matrices and rational scalars."""
from fractions import Fraction as F
from math import frexp
import numpy as np

N = 64
HALF = N//2
BITS = 42
UNIT = 1 << BITS
DROP = (10**9, 10**8, 10**7, 10**6, 10**5, 10**4, 10**3, 10**2, 10, 1)


def full(data, dtype):
    assert len(data)==N*(N+1)//2
    a = np.empty((N,N),dtype=dtype)
    a[*np.triu_indices(N)] = data
    a[np.tril_indices(N,-1)] = a.T[np.tril_indices(N,-1)]
    return a


def traces(a):
    d = a.diagonal()
    return [sum(d[:HALF]),sum(d[HALF:])]


def mesh(a):
    if a.size==0:
        return 0, []
    assert np.isfinite(a).all()
    k = 49-frexp(float(np.abs(a).max()))[1]
    assert -50<=k<=160
    return k, np.rint(np.ldexp(a,k)).astype(np.int64).reshape(-1).tolist()


def price(G,t,s2,r):
    """Numerical only. Return a weighted minimizer in the small Gram coordinates."""
    d = np.sqrt(np.repeat([t,1-t],HALF))
    a = d[:,None]*G*d
    vals,V = np.linalg.eigh(a)
    assert vals[0]>=-1e-9*np.trace(a)
    active = vals>s2
    tau = np.sqrt(vals[active])
    z = tau/np.sqrt(s2)-1
    Q = (d[:,None]*V[:,active])*(np.sqrt(z)/tau)
    H = Q.T @ G
    X = H/(1+z)[:,None]
    # Squared bias and batch-size term at the ridge solution, by column.
    lengths = G.diagonal()-np.sum(X*H,axis=0)
    shared = s2*(r+np.sum(z))
    loss = [float(shared+u.sum()) for u in (lengths[:HALF],lengths[HALF:])]
    h = r*s2+np.trace(a)-np.sum((tau-np.sqrt(s2))**2)
    assert abs(h-(t*loss[0]+(1-t)*loss[1]))<=2e-9*(s2+np.trace(a))
    return loss,Q,X


def estimate(meta,case):
    G = full(meta["small_gram"],float)
    ss = float(F(case["sigma2"]))
    r = case["width"]
    ww = list(map(float,traces(G)))
    assert min(ww)>0 and ss>0 and r>=N

    def at(n):
        costs,U,V = price(G,n/UNIT,ss,r)
        return [a/c for a,c in zip(costs,ww,strict=True)],costs,U,V

    _,eq,eqQ,_ = at(UNIT//2)
    lo,hi = 0,UNIT
    tests = 1
    while True:
        # Endpoints are included for inactive constraints and weak ties.
        if tests==1:
            trial=0
        elif tests==2:
            trial=UNIT
        else:
            trial=(lo+hi)//2
        frac,loss,Q,X = at(trial)
        tests+=1
        if frac[0]==frac[1]:
            break
        if frac[0]>frac[1]:
            if trial==UNIT or hi==lo+1:
                break
            lo = trial
        else:
            if trial==0 or hi==lo+1:
                break
            hi = trial
    t = trial/UNIT
    value = (t*loss[0]+(1-t)*loss[1])/(t*ww[0]+(1-t)*ww[1])
    num = dict(equal=eq,equal_rank=eqQ.shape[1],rank=Q.shape[1],price=trial,evaluations=tests,
               ratios=frac,relative=float(value),losses=loss)
    return num, dict(price=trial, Q=list(mesh(Q)),X=list(mesh(X)))


def passes(A):
    """Certify strict positivity by one-sided integral Schur elimination."""
    while len(A)>0:
        pivot = A[0,0]
        if type(pivot)!=int or pivot<=0:
            return False
        v = A[1:,0]
        cost = (v[:,None]*v)//pivot
        A = A[1:,1:]-cost
        A[np.diag_indices(len(A))] -= len(A)
    return True


def positive(B,unit,t,s2,etas):
    """Sufficient exact test of (18), on the positive price support."""
    scale = 1 << 84
    mult = scale*unit/s2
    if t==0:
        B = B[HALF:,HALF:]
    elif t==1:
        B = B[:HALF,:HALF]
    ratio = [F(1,a) for a in (t,1-t) if a]
    off = (-B*mult.numerator)//mult.denominator
    ii = np.diag_indices(len(off))
    for eta in etas:
        assert eta>=1
        floors = [(scale*eta**2*b)//1 for b in ratio]
        check = off.copy()
        # Two floors on the diagonal, one elsewhere.
        check[ii] += np.repeat(np.array(floors,dtype=object),HALF)-(len(off)+1)
        if passes(check):
            return eta
    return None


def verify(gram,case,trial,eta=None):
    """The only certification routine. The proposed coordinates can be arbitrary."""
    assert case["available"] and case["width"]>=N
    assert type(trial["price"])==int and 0<=trial["price"]<=UNIT
    t = F(trial["price"],UNIT)
    s2 = F(case["sigma2"])
    assert s2>0
    G = full(gram["numerators"],object)
    assert all(type(v)==int for v in G.flat)
    g = F(2)**gram["powers"]
    (a,A),(b,Z) = trial["Q"],trial["X"]
    assert all(type(v)==int for v in [a,b,*A,*Z])
    assert len(A)==len(Z)<=N*N and len(A)%N==0
    rank = len(A)//N
    Q = np.array(A,dtype=object).reshape(N,rank)
    X = np.array(Z,dtype=object).reshape(rank,N)
    q,x = F(2)**(-a),F(2)**(-b)
    assert a+b>=0
    base = 1 << (a+b)
    den = F(1,base)
    if rank:
        R = -(Q@X)
        R[np.diag_indices(N)] += base
        H = G@R
        B = R.T@H
        shared = g*q*q*sum((Q*(G@Q)).flat)
    else:
        H = G*base
        B = H*base
        shared = F(0)
    u = den*den*g
    ww = [w*g for w in traces(G)]
    assert min(ww)>0
    nx = [sum((v*v).flat)*x*x for v in (X[:,:HALF],X[:,HALF:])]
    first = s2*(case["width"]+shared)
    ratios = [(first+e*u+z)/w for e,z,w in zip(traces(B),nx,ww,strict=True)]
    upper = max(ratios)
    etas = (F(eta),) if eta is not None else (1+F(1,i) for i in DROP)
    slack = positive(B,u,t,s2,etas)
    if eta is not None:
        assert slack==F(eta)
    if not slack:
        return dict(eta=None,upper=str(upper),lower=None,resolved="unknown",tight=False)
    def blend(z):
        return t*z[0]+(1-t)*z[1]
    lower = (s2*case["width"]+2*den*g*blend(traces(H))/slack-u*blend(traces(B))/slack**2)/blend(ww)
    assert upper>=lower
    if case["guaranteed"]:
        assert lower<=F(1,4)
    if case["constant_exceeds"]:
        assert upper>F(1,4)
    verdict = "yes" if 4*upper<=1 else "no" if 4*lower>1 else "unknown"
    return dict(eta=str(slack),upper=str(upper),lower=str(lower),resolved=verdict,
                tight=upper-lower<=F(1,100000))
