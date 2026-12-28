"""Extend the positivity proof to exact row repetitions. Never change the table."""
import sys
from types import SimpleNamespace

import numpy as np
import measure_rays as rays


def classes(a):
    buckets={}
    for i,v in enumerate(a):
        buckets.setdefault(tuple(v),[]).append(i)
    return list(buckets.values())


def positive(mat):
    m,scale=ORIGINAL.packed_integer(mat)
    n=len(m)
    assert m.shape==(n,n) and np.array_equal(m,m.T)
    groups=classes(m)
    pivots=[row[0] for row in groups]
    a=mat[np.ix_(pivots,pivots)]
    p,d=ORIGINAL.positive(a)
    index=np.empty(n,dtype=int)
    for i,row in enumerate(groups):
        index[row]=i
    assert np.array_equal(m*d,p[np.ix_(index,index)]*scale)
    return m,scale


# Capture the original module and use its methods except for this certifier.
ORIGINAL=rays.paid


def main():
    name=sys.argv.pop(1)
    if name=="rays":
        program=rays
    elif name=="regions":
        import regions_checked as program
    else:
        assert name=="critical"
        import critical as program
    program.paid=SimpleNamespace(positive=positive,moments=ORIGINAL.moments,
                                 order_exact=ORIGINAL.order_exact)
    program.main()


if __name__=="__main__":
    assert __debug__
    main()
