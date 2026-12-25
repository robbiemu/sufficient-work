"""Boundary and information tests with the primary W4A8 implementation."""
from fractions import Fraction as F
from math import factorial
from random import Random

import numpy as np

from dyadic import costs
from frontier import grouped


def two(e):
    return F(2)**e


eta = F(65504, 32768)
K = 48*7*eta*two(167)
MASK = (1 << 488)-1


def split(n, count, step):
    assert 0 <= n < 1 << (count*step)
    return [n >> (i*step) & ((1 << step)-1) for i in range(count)]


def hidden(z):
    return two(-313)*(z % 2**216) + eta*two(-97)*(z >> 216)


def read(x):
    q, r = divmod(x, eta*two(-97))
    z = int(q << 216) + int(r*two(313))
    assert 0 <= z <= MASK and hidden(z) == x
    return z


def build(words, perm, offsets):
    """Explicit matrix and both 32-column batches, stored transposed."""
    g = len(perm)
    m, k = g*64, 6*g+88
    w = np.zeros((m,k))
    v, u = 2.**15, 2.**-24
    x = np.zeros((2,32,k))
    x[:,:14,1] = -u
    x[:,14:,2:4] = [2**22, 2**24]
    assert sorted(perm)==list(range(g))
    for i,r in enumerate(perm):
        a, b = 4+6*i, 64*i
        w[b:b+2,:2] = [10.5*u,u]
        w[b+2:b+5,0] = 7*v
        w[b+2:b+5,2] = v
        w[b+5:b+53,2] = 7*v
        w[b+5:b+53,a+5] = 8192
        for j,mag in enumerate((2.**-133,2.**-25,4,1./8,8192)):
            w[b+j,a+j] = mag
        for t,arr in enumerate(words):
            z = arr[i]
            assert 0 <= z <= MASK
            y = x[t,:,a:a+6]
            for col,n in enumerate([14,14,18]):
                bits = [108,108,144][col]
                val = z % (1 << bits)
                z >>= bits
                start = 0 if col < 2 else 14
                y[start:start+n,col] = [
                    d*2.**(-133+8*j) for j,d in enumerate(split(val,n,8))]
            y[14:30,3] = [(d+(128 if j < 15 else 0.5))*2.**(16+7*j)
                          for j,d in enumerate(split(z % (1<<112),16,7))]
            y[14:17,4] = [(d+(128 if j < 2 else 0.5))*2.**(112+7*j)
                          for j,d in enumerate(split(z>>112,3,7))]
            y[14,5] = (128 if t==0 else -128-r)*2.**120

    w[53,0] = 2.**127
    for t,arr in enumerate(offsets):
        assert len(arr)==4
        for j,val in enumerate(arr):
            assert 0 <= val < 2**519
            a = 6*g+4
            for i,d in enumerate(split(val % (1<<400),50,8)):
                e = -266+8*i
                s = min(127,e+133)
                w[53,a] = 2.**s
                x[t,14+j,a] = d*2.**(e-s)
                a += 1
            for i,d in enumerate(split(val >> 400,17,7)):
                e = 134+7*i
                s = min(127,e-16)
                w[53,a:a+2] = [2.**s,-2.**s]
                x[t,14+j,a:a+2] = [(128+d)*2.**(e-s),128*2.**(e-s)]
                a += 2
            assert a == k
    return w,x


def measure(pair, permutation, extras):
    w,x = build(pair,permutation,extras)
    table = costs(w,*x)
    tick = table["gcd"]*two(table["unit"])
    for t,arr in enumerate(extras):
        for opt in range(2):
            assert tick*table["rows"][53][opt][t]==sum(n*n for n in arr)*two(-532)
    raw = grouped(table["rows"],64)
    values = [[tuple(tick*x for x in opt) for opt in tile] for tile in raw]
    gains = [(a-c,b-d) for ((c,d),(a,b)) in values]
    pin = table["x_sha256"], tuple(rec["code_sha256"] for p in table["pieces"] for rec in p["choices"])
    return gains,values,pin


def main():
    rng = Random(4380152)
    zero = [[0]*4]*2
    R = measure([[0],[0]],[0],zero)[0][0][0]-128*K
    assert abs(R)<5*K and 128*hidden(MASK) < 98*K
    assert hidden(MASK)<K
    tests = thresholds = 0
    for g in [1,2,4,7]:
        perm = list(range(g))
        ids = measure([[0]*g]*2,perm,zero)[2]
        for kind in range(6):
            rng.shuffle(perm)
            words = [[(0 if kind==0 else MASK if kind==1 else
                       MASK*((i+t)%2) if kind==2 else rng.getrandbits(488))
                      for i in range(g)] for t in range(2)]
            extras = [[0 if kind==0 else (1<<519)-1 if kind==1 else rng.getrandbits(518)
                       for _ in range(4)] for t in range(2)]
            gains,vals,pin = measure(words,perm,extras)
            assert pin == ids
            for i,(first,second) in enumerate(gains):
                assert read(first-128*K-R)==words[0][i]
                assert read(second+(128+perm[i])*K-R)==words[1][i]
                assert first>123*K and second<0
            allcosts = []
            for flip in range(1<<g):
                f,s = (sum(tile[1-(flip>>i & 1)][t] for i,tile in enumerate(vals))
                       for t in range(2))
                allcosts.append((s,f,flip))
            for j in range(g+1):
                b = min(s for s,f,m in allcosts if m.bit_count()>=j)
                good = [(f,m) for s,f,m in allcosts if s<=b]
                value, solution = min(good)
                assert sum(f==value for f,m in good)==1
                assert solution==sum(1<<i for i,r in enumerate(perm) if r<j)
                if j:
                    i = (solution ^ prev[2]).bit_length()-1
                    assert (prev[1]-value,prev[0]-b)==gains[i]
                prev = b,value,solution
                thresholds += 1
            tests += 1
    print(tests, "W4A8 pairs checked,",thresholds,"unique prefix optima, no code differences within size")
    for i in range(488):
        assert read(hidden(1<<i))==1<<i and read(hidden(MASK ^ (1<<i)))==MASK ^ (1<<i)
    print("976 isolated digit checks")
    for g,k in [(2,896),(14,896),(76,896),(14,4864),(128,896)]:
        L = (k-1).bit_length()
        upper = 2*(1046+(2048*g-1).bit_length()+2*L+g*(517+2*L))
        latent = 1038+488*g
        order = (factorial(g)-1).bit_length()
        print("groups",g,"width",k,"mask lower",latent+order,"both lower",
              2*latent+order,"fixed upper",upper)


if __name__ == "__main__":
    main()
