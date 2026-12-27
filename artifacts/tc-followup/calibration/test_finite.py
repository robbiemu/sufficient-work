"""Exact table, packet and Gram checks on short synthetic examples."""
from fractions import Fraction as F
import numpy as np
import finite_sample as s
import finite_prices as prices
from finite_shifts import choose


def table():
    h = s.SHIFT
    assert h.shape==(256,64) and np.min(h)==0 and np.max(h)==3
    for i in range(64):
        assert list(np.bincount(h[:,i]))==[64]*4
        for j in range(i):
            assert list(np.bincount(4*h[:,i]+h[:,j]))==[16]*16
    print("all 2016 shift pairs uniform")


def fields():
    signs = np.array([-1,1,1,1,-1,1,-1,-1])
    x = np.tile(np.array([-127.375,127.375,0,1/3]),(64,16))
    w = np.tile(np.array([-7.375,7.375,-3.5,0]),(8,16))
    for i in range(16):
        message,y,z = s.encode(w,x,signs,32768,i)
        assert len(message)==4+1+256+4096 and message[4]==0b00101110
        a,b,c = s.decode(8,message)
        assert np.array_equal(y,b) and np.array_equal(z,c)
        assert np.max(abs(y))<8 and np.max(abs(z))<128
        assert np.array_equal(a,s.transform(y@z,signs,True))
        for bad in (message[:-1],message+b"x"):
            try:
                s.decode(8,bad)
            except ValueError:
                pass
            else:
                raise AssertionError("accepted invalid size")
    print("16 interleaved endpoint packets and 32 malformed lengths passed")


def construction():
    for k in (1,7,28):
        rng = np.random.default_rng(k)
        A = rng.normal(size=(64,k))
        B = rng.normal(size=(k,64))
        C = A@B
        case = choose(64,F(float(max(np.sum(C*C,axis=0)))),[F(v) for v in s.parts(C)],4)
        out = s.example(C,A,B,case,k)
        assert out["valid"] and out["rank"]==k
    print("three numerical sender and receiver checks passed")


def space():
    g = dict(powers=0,numerators=[4*int(i==j) for i in range(64) for j in range(i,64)])
    env = prices.envelope(g,{"Q":[0,[1]+[0]*63],"X":[0,[1]+[0]*63]})
    assert env["left"]=="4" and env["right"]==["1","0"] and env["residual"]==["124","128"]
    assert F(env["bound"])>=2 and (F(env["bound"])-2)**2>=64*128
    a = prices.envelope(g,{"Q":[0,[]],"X":[0,[]]})
    assert a["residual"]==["128","128"] and a["left"]=="0"
    for u in (0,1,17,F(1,3),F(1,2**210)):
        assert prices.upper_root(F(u))**2>=u
    meta = dict(m=128,exponent=0,largest_column_sq=4,frobenius_sq=[128,128])
    old = choose(128,4,[128,128],1)
    assert prices.require(meta,a)["word"]==old["word"]
    rank1 = dict(powers=0,numerators=[4]*2080)
    small = prices.envelope(rank1,{"Q":[0,[1]+[0]*63],"X":[0,[1]*64]})
    assert small["left"]=="4" and small["right"]==["32","32"] and small["residual"]==["0","0"]
    assert prices.require(meta,small)["word"]<old["word"]
    print("three exact subspace envelopes, five root and two step checks passed")


if __name__=="__main__":
    assert __debug__
    table()
    fields()
    construction()
    space()
