"""Exact arithmetic regressions. All brackets checked against known optima or independent bounds."""
from fractions import Fraction as F
import numpy as np
import interval as c
import product_gram as pg


def toy(A,tier):
    G,counts = pg.exact(A.astype(object))
    assert np.array_equal(G,A.astype(object).T@A.astype(object))
    gram = dict(numerators=G[np.triu_indices(64)].tolist(),powers=0)
    meta = dict(small_gram=list(map(float,gram["numerators"])))
    case = dict(width=64,sigma2="1",available=True,guaranteed=False,constant_exceeds=False)
    num,w = c.estimate(meta,case)
    z = c.verify(gram,case,w)
    assert c.verify(gram,case,w,z["eta"])==z
    l,u = F(z["lower"]),F(z["upper"])
    assert 0<=u-l<F(1,10**5)
    assert l-F(1,10**8)<=F(num["relative"])<=u+F(1,10**8)
    print(tier,counts["limbs"],w["price"],num["rank"],z["resolved"],round(float(u),9))
    return l,u


def main():
    n=64
    # Identical tasks. One active dimension at every positive price.
    for a in (1,2,9,23,64):
        A = np.zeros((n,n),dtype=np.int64)
        A[0,0]=A[0,32]=a
        l,u=toy(A,"shared")
        assert l<=F(64+2*a-1,a*a)<=u
    # Orthogonal equally strong tasks on all 64 axes.
    for a in (1,2,3,32,187):
        l,u=toy(a*np.eye(n,dtype=np.int64),"orthogonal")
        if a==1:
            assert l<=F(96,32)<=u
        else:
            # Exact maximum at equal pricing, relative value 2*sqrt(2)/a.
            assert 0<=l and l*l<=F(8,a*a)<=u*u
    # A dominated budget endpoint.
    A=np.zeros((n,n),dtype=np.int64)
    A[0,0],A[0,32]=1,1000
    l,u=toy(A,"endpoint")
    assert l<=65<=u
    # Reject a putative dual matrix with norm 9 at cap 1.
    gram=dict(numerators=(81*np.eye(n,dtype=int))[np.triu_indices(n)].tolist(),powers=0)
    t = dict(price=c.UNIT,Q=[0,[]],X=[0,[]])
    case = dict(available=True,width=n,sigma2="1",guaranteed=False,constant_exceeds=False)
    assert c.verify(gram,case,t)["eta"] is None
    assert not c.passes(np.array([[1,2],[2,1]],dtype=object))
    assert not c.passes(np.array([[0]],dtype=object))
    assert c.passes(np.array([[20,-1],[-1,20]],dtype=object))
    rng=np.random.default_rng(612)
    for m in (3,128,896):
        a = rng.integers(-(1<<31),1<<31,size=(m,12),dtype=np.int64).astype(object)
        y = a*(1<<113)+a
        b,ac=pg.exact(y)
        assert np.array_equal(b,y.T@y)
        print("wide integers",m,ac)
    print("all checks passed")


if __name__=="__main__":
    assert __debug__
    main()
