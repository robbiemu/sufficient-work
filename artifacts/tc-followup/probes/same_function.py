"""Integer representation and boundary checks for the single-function family."""
from fractions import Fraction as F
from math import isqrt
from struct import pack,unpack

D = 1<<22
S = D<<12
l = D//64
delta = D//128


def tail(r, bits):
    assert 0 <= r < (1<<bits)
    seq = [((r>>i)&1) << (i//2) for i in range(bits) for _ in range(1+i%2)]
    assert sum(x*x for x in seq)==r
    return seq


def exactly(z):
    return unpack("!f",pack("!f",z))[0]==z


def verify():
    weights = []
    for i in range(1,65):
        a = (delta if i<=16 else 0)+2*i
        b = -(a//2)
        k = a*a+b*b+2*delta*delta+2*l*l+1
        assert 10000*k<8*D**2
        h = isqrt(D*D-k)
        z = tail(D*D-k-h*h,23)
        assert all(exactly(x/D) for x in [a,b,delta,l,h,*z])
        assert 2000*h>1999*D and 1000*h*h>999*D*D
        signed = [0,0]
        signed[int(i>16)] = (-1)**i*h
        norm = a*a+b*b+2*delta*delta+2*l*l+sum(t*t for t in signed+z)
        weights.append((a,b,signed,norm))
    assert sorted(range(1,65),key=lambda i:-weights[i-1][0])==[*range(16,0,-1),*range(64,16,-1)]
    for j in range(1,1065):
        t = 3*j
        v = [t,*tail(4096**2-t*t,25)]
        v2 = sum(x*x for x in v)
        assert v2==4096**2 and exactly(2*j/S)
        assert all(exactly(u/S) and exactly(64*u/S) for u in v)
        assert all(l*64*u == D*u for u in v)
        for a,b,_,norm in weights:
            assert (norm<<24)+v2==S**2
            assert ((a+2*b)<<12)+2*t==3*(2*j)
    print("candidate-level combinations",1064*64,"unit length and exact cosine")
    print("variable and completion widths",len(v),len(z),"maximum shear distance",F(16,l))
    assert F(16,l)==F(1,4096)
    print("all logits and input Jacobians fixed by the zero shear product")
    # Check the two possible prior probabilities and both signs symbolically.
    for eta in [-1,1]:
        for d in [1,2]:
            p = F(1,4*d) if eta==1 else 1-F(1,4*d)
            assert 4*eta*d*(p-(1-eta)//2)==1
            assert 2*eta*(F(1,2)-(1-eta)//2)==1
    assert F(12*(delta-128),D)>F(9,100)
    assert (F(7,5)+F(24,2000))**2 < 2
    assert F(24,2000)/F(9,100) + F(24,31)/F(7,5)<F(4,5)
    checks = 0
    for centered in [0,1]:
        def axes(j,k):
            w = [4*int((i<16 and i!=j) or i==k)-centered for i in range(64)]
            cols = [[t[0],*t[2]] for t in weights]
            return [sum(a*b for a,b in zip(w,col)) for col in zip(*cols)]

        x,a,b = axes(-1,-1)
        assert x*100>9*4*D and (a*a+b*b)*2000**2<=(24*4*D)**2
        for j in range(16):
            for k in range(16,64):
                _,a,b = axes(j,k)
                assert (a*a+b*b)*25>49*(4*D)**2
                checks += 1
    print("exchange checks",checks)


if __name__=="__main__":
    assert __debug__
    verify()
