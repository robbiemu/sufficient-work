"""Small full-coordinate checks of the response and the rank limit."""
from itertools import product
import numpy as np

import linear_rank as lr
from shear_rank import PRIMES


def check():
    assert [lr.minimum(m,k) for m,k in [(128,896),(896,4864),(896,896),(4864,896)]] == [1,1,2,6]
    a = np.array([[1.,0.,0.],[0.,1.,0.]])
    b = np.array([[1.],[0.],[0.]])
    h = np.array([[0.,0.,1.],[0.,0.,1.]])
    assert lr.certify(a,b,h,1,False)["certified"]
    assert not lr.certify(a,b,h[:,::-1],1,False)["certified"]
    for x,y in product((-1,1), repeat=2):
        z = np.array([[x,-x*x*y],[y,-x]])
        assert not (z@z).any() and tuple(z[:,0]) == (x,y)
    rng = np.random.default_rng(719)
    count = 0
    for k,s,r in ((4,1,2),(6,2,1),(9,2,3),(12,3,3)):
        for restricted in (False,True):
            n = k-s-r if restricted else 0
            width = n or k-s
            m = s*width
            a,h = [rng.integers(-2,3,size=(m,k)).astype(float) for _ in range(2)]
            b = np.zeros((k,r))
            b[n:n+r] = np.eye(r)
            v = np.zeros((k,s))
            v[n+r:] = [[j**z for z in range(1,s+1)] for j in range(1,k-n-r+1)]
            if restricted:
                p = np.eye(k)[:,:n]
            else:
                free = [i for i in range(k) if not r <= i < r+s]
                p = np.eye(k)[:,free]
                p[r:r+s] = np.linalg.solve(v[r:r+s].T,-v.T@p)
                assert np.max(np.abs(p-p.round())) < 1e-6
                p = p.round()
            assert not (v.T @ b).any() and not (v.T @ p).any()
            rows = np.empty((m,m),dtype=np.int64)
            for j in range(s):
                for i in range(width):
                    z = np.outer(p[:,i],v[:,j])
                    assert not (z@z).any() and not (z@b).any()
                    rows[:,j*width+i] = np.sum((a@z)*h,axis=1)
            for prime in PRIMES:
                meta, obs = lr.response(a,b,h,s,restricted,prime)
                assert meta["left"] == width and np.array_equal(obs,rows % prime)
                count += 1
    print("rank thresholds and nonlinear exception passed")
    print("explicit response matrices",count)


if __name__ == "__main__":
    assert __debug__
    check()
