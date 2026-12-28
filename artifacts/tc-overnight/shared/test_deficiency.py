"""Independent exact span and successful and failed response checks."""
from fractions import Fraction as Q
from itertools import product
import numpy as np

from deficiency import diagnosis, rank_basis
import shear_rank as sr


def rational_rank(rows):
    a = [[Q(float(x)) for x in r] for r in rows]
    n = 0
    for j in range(len(a[0])):
        k = next((k for k in range(n, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[n], a[k] = a[k], a[n]
        z = a[n][j]
        a[n] = [v/z for v in a[n]]
        for i in range(n+1, len(a)):
            u = a[i][j]
            a[i] = [x-u*y for x,y in zip(a[i],a[n],strict=True)]
        n += 1
    return n


def main():
    n = 0
    for data in product((-1.,0.,1.), repeat=6):
        b = np.array(data).reshape(3,2)*np.array([2.**-40,2.**5])
        b = np.column_stack((b, b[:,0]+b[:,1], b[:,1], np.zeros(3)))
        f = rank_basis(b)
        assert f["rank"] == rational_rank(b.T) == len(f["basis"])
        if f["rank"]:
            assert rational_rank(b[:,f["basis"]].T) == f["rank"]
        n += 1
    print("dyadic rank checks", n)
    # Two weight rows, three activations. Last four rows of b have rank two.
    b = np.zeros((6,3))
    b[2] = (1,0,1)
    b[3] = (0,1,1)
    b[0,2] = 1
    a = np.eye(2,6)
    h = np.zeros_like(a)
    h[:,4] = [1,2]
    assert not sr.test(a,b,h,1,1)["certified"]
    good = diagnosis(a,b,h,1,1)
    assert good["frame"]["rank"] == 2
    assert good["sparse"]["response"]["det"] == 2
    h[1,4] = 0
    bad = diagnosis(a,b,h,1,1)
    assert not bad["sparse"]["certified"]
    assert all(reason == "response pivot" for _,reason in bad["sparse"]["failed"])
    print("dependent activation examples, verified determinant 2 and singular response")


if __name__ == "__main__":
    assert __debug__
    main()
