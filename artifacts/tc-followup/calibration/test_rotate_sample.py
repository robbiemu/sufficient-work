"""Small, offline packet, no-wrap and transform checks."""
from fractions import Fraction as F
import numpy as np
import rotate_sample as rs


def dct():
    rng = np.random.default_rng(483)
    for m in (1,2,3,8,13,64,89,128):
        D = np.sqrt(2./m)*np.cos(np.pi*np.arange(m)[:,None]*(np.arange(m)+.5)/m)
        D[0] /= np.sqrt(2.)
        for n in (1,7,m):
            s = rng.choice([-1,1],size=m)
            a = rng.normal(size=(m,n))
            y = rs.transform(a,s)
            np.testing.assert_allclose(y,D@(s[:,None]*a),rtol=0,atol=2e-13)
            np.testing.assert_allclose(rs.transform(y,s,True),a,rtol=0,atol=1e-13)
            np.testing.assert_allclose(rs.transform(a,s,True),s[:,None]*(D.T@a),rtol=0,atol=2e-13)
    print("24 signed transform shapes, both directions and composition passed")


def packet():
    m = 8
    word = 32896
    s = np.array([1,-1,1,-1,-1,1,1,1])
    a = np.tile(np.arange(16)-7.5,(m,4))
    b = 1.5*np.tile(np.arange(256)-127.5,16).reshape(64,64)
    for h in (0,1,32767,32768,65534,65535):
        seed = np.full((2,64),h,dtype="<u2")
        u,v = rs.shifts(seed)
        data,(w,x) = rs.encode(a,b,s,word,None,seed)
        assert len(data)==2+1+256+4096+256 and data[2]==0b11100101
        assert len(set(data[259:-256]))==256
        out,c,d = rs.decode(m,data)
        assert np.array_equal(c,w) and np.array_equal(d,x)
        copy,_ = rs.encode(a,b,s,word,(u,v))
        assert copy==data[:-256]
        assert np.array_equal(rs.decode(m,copy,(u,v))[0],out)
        for bad in (data[:-1],data+b"0",data[:-256]):
            try:
                rs.decode(m,bad)
            except ValueError:
                pass
            else:
                raise AssertionError("invalid packet length")
    # At exactly zero dither the upper endpoint can wrap on a tie.
    # This event has measure zero in the continuous model. No finite midpoint is zero.
    data,(w,_) = rs.encode(a,b,s,word,(0.,0.))
    assert w[0,-1]==8 and rs.decode(m,data,(0.,0.))[1][0,-1]==-8
    print("12 valid packets, 18 invalid lengths and a tie wrap passed")


def examples():
    for m in (64,128):
        for seed in (1,7,99):
            rng = np.random.default_rng(seed)
            a,b = rng.normal(size=(m,21)),rng.normal(size=(21,64))
            if seed==99:
                a *= 0
            C = a@b
            c = F(float(np.max(np.sum(C*C,axis=0))))
            f = [F(y) for y in rs.parts(C)]
            result = rs.witness(C,a,b,rs.rotation.choose(m,c,f),seed)
            assert result["valid"] and result["rank"]==(0 if seed==99 else 21)
    print("six small shared-factor reconstructions passed, including zero rank")


if __name__=="__main__":
    assert __debug__
    dct()
    packet()
    examples()
