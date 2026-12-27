"""Lightweight integer table, numerical packet and native transform checks."""
from fractions import Fraction as F
import numpy as np
import native
import native_sample as s


def test():
    for m,(r,q) in native.TABLE.items():
        raw = [[1]] if q is None else native.paley(q)
        h = len(raw)
        ix = [0,1,h,m-1,m//2,m//3]
        a = np.zeros((m,len(ix)))
        a[ix,np.arange(len(ix))] = 1
        t = s.flat(a)
        for j,y in enumerate(ix):
            for i in range(m):
                val = (-1)**((i//h & y//h).bit_count())*raw[i%h][y%h]
                assert abs(np.sqrt(m)*t[i,j]-val)<1e-14
        assert np.max(abs(s.flat(t)-a))<1e-13
        first,second,x = native.level(m)
        # Adjacent rational comparison before the selected level.
        assert first>second and 64*m*native.tail(x-F(1,100))>F(9,10)
    print("six columns of each tensor checked independently, involutions and level predecessors passed")
    m = 128
    a = np.resize(np.array([-7.,7.,0.,.5]),(m,64))
    b = np.resize(np.array([-127.,127.,0.,.5]),(64,64))
    v = np.resize(np.array([-1,1,1,-1]),m)
    buf,x,y = s.encode(a,b,v,32768,0)
    assert len(buf)==(16+m+64*(4*m+512))//8
    h,p,q = s.decode(m,buf)
    assert np.array_equal(x,p) and np.array_equal(y,q)
    assert np.array_equal(h,v[:,None]*s.flat(x@y))
    for bad in [buf[:-1],buf+b"x"]:
        try:
            s.decode(m,bad)
        except ValueError:
            pass
        else:
            raise AssertionError("bad length")
    print("one-state endpoints, exact reconstruction and length guard passed")
    rng = np.random.default_rng(123)
    for k in (1,11):
        A,B = rng.normal(size=(m,k)),rng.normal(size=(k,64))
        C = A@B
        meta = dict(exponent=0,m=m,largest_column_sq=F(float(max(np.sum(C*C,axis=0)))),
                    frobenius_sq=[F(t) for t in s.parts(C)])
        record = s.example(C,A,B,native.screen(meta,"cubic"),k)
        assert record["valid"] and record["rank"]==k
    print("two small numerical reconstructions passed")


if __name__=="__main__":
    assert __debug__
    test()
