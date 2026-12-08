"""Check the field and moment certificate and compare the two C field arithmetic paths."""
import argparse
import ctypes as c
from decimal import Context, Decimal
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import random
import numpy as np
import gf32

MOD=(1<<32)|0x8d


def poly_rem(x,f):
    while x.bit_length()>=f.bit_length():
        x ^= f << (x.bit_length()-f.bit_length())
    return x


def poly_gcd(a,b):
    while b:
        a,b=b,poly_rem(a,b)
    return a


def product(a,b):
    raw=0
    for i in range(32):
        if (b>>i)&1:
            raw ^= a<<i
    return poly_rem(raw,MOD)


def polynomial(x,c):
    power=1
    total=0
    for coeff in c:
        total ^= product(coeff,power)
        power=product(power,x)
    return total


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("out",type=Path)
    a=ap.parse_args()
    x=2
    for k in range(1,33):
        x=product(x,x)
        if k==16:
            gcd=poly_gcd(x^2,MOD)
            assert gcd==1
    assert x==2
    shift,z=F(2,5),F(73,20)
    normal_moment=sum(math.comb(12,2*i)*shift**(12-2*i)*math.prod(range(1,2*i,2)) for i in range(7))
    risk=normal_moment/(shift+z)**12
    c100=Context(prec=100)
    assert z*z < 2*F(c100.next_minus(c100.ln(Decimal(800))))
    assert risk < F(1,800)
    # The finite midpoint's even moments are bounded by the equal-variance-proxy Gaussian
    # uniformly over all phases. All input powers needed by the Markov polynomial appear here.
    for j in range(1,7):
        assert F(3**j,2*j+1)<=math.prod(range(1,2*j,2))
    rand=random.Random(0x647279)
    pairs=[(0,0),(1,1),(1<<31,1<<31),(0xffffffff,0xffffffff)]
    pairs.extend((rand.getrandbits(32),rand.getrandbits(32)) for _ in range(1024))
    for a0,b0 in pairs:
        assert product(a0,b0)==gf32.lib.field_product(a0,b0)
    portable=c.CDLL(str(Path(__file__).with_name("field32-portable.dylib")))
    portable.dither_page.argtypes=gf32.lib.dither_page.argtypes
    portable.dither_page.restype=None
    coeff=np.frombuffer(gf32.SEED,dtype="<u4")
    digits=hashlib.sha256()
    for page in range(511):
        primary=gf32.digits(page,gf32.SEED).astype(np.uint16)
        alt=np.empty_like(primary)
        first=page*(128*128)
        portable.dither_page(first,primary.size,coeff,alt)
        assert np.array_equal(primary,alt)
        if page%11==0:
            for idx in (0,127,128,16383):
                assert int(primary.flat[idx])==(polynomial(first+idx,coeff.tolist())&65535)
        digits.update(alt.astype("<u2").tobytes())
    result=dict(field_modulus=hex(MOD),half_GCD=gcd,full_rabin_remainder=x,
                markov_fraction=str(risk),markov_upper=float(risk),
                seed=gf32.SEED.hex(),tested_field_products=len(pairs),
                compared_digits=511*128*128,digits_sha256=digits.hexdigest())
    with a.out.open("x") as f:
        json.dump(result,f,indent=2,sort_keys=True);f.write("\n")
    print(result)


if __name__=="__main__":
    main()
