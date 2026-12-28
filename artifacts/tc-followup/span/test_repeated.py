"""Regression for two strict-rank stops and repeated-direction covariance."""
import numpy as np
from repeated import positive, ORIGINAL
import repeated_orientation as rep


def must_fail(f,g):
    try:
        f(g)
    except (np.linalg.LinAlgError,AssertionError):
        return
    raise AssertionError("nondegeneracy check unexpectedly passed")


def run():
    idx=[0,0,1]
    g=np.eye(2)[np.ix_(idx,idx)]
    must_fail(ORIGINAL.positive,g)
    m,scale=positive(g)
    assert np.array_equal(m,scale*g)
    h=g.copy()
    h[0,1]=h[1,0]=1+2**-50
    must_fail(positive,h)
    print("singular copy certified, nearby indefinite perturbation rejected")
    for source in ([0,1,2,3]*16+[0,1,1,2], [0,1,2,3,4,5,6,7]*8+[0,1,2,3]):
        g=np.eye(max(source)+1)[np.ix_(source,source)]
        must_fail(rep.o.separate,g)
        q,active,groups=rep.partition(g)
        p,r,stats=rep.base(g,q,active)
        assert len(groups)==len(q)+len(active)
        assert len(q) in (3,4)
        assert np.array_equal((p+np.diag(r)).diagonal(),np.ones(64))
        a=list(range(0,64,4))
        b=list(range(1,64,4))
        c=rep.grouped(g[:64,:64],p,r,active,a,b)
        assert c["approx"]==c["actual"]
        # Grouped variance from direct perturbations of a single class-pair dot.
        u,v=rep.o.p.vector(a),rep.o.p.vector(b)
        l=c["lambda0"]
        j=np.outer(u,v)+np.outer(v,u)-.8*(l*np.outer(u,u)+np.outer(v,v)/l)
        variance=sum((2*sum(j[i,k] for i in row for k in other))**2
                     for h,row in enumerate(active) for other in active[:h])
        assert abs(c["variance1"]-variance)<1e-10
        print(len(q),len(active),c["actual"],round(c["variance1"],5))
    z=np.eye(68)
    q,active,groups=rep.partition(z)
    p,r,_=rep.base(z,q,active)
    assert len(groups)==68 and len(q)==4 and np.array_equal(p+np.diag(r),z[:64,:64])
    assert rep.grouped(z[:64,:64],p,r,active,a,b)==rep.o.check(z[:64,:64],p+np.diag(r),r,a,b)
    print("identity agrees with the original check")


if __name__=="__main__":
    assert __debug__
    run()
