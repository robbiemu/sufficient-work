"""Adversarial signed loss sketches and tiny exhaustive oracle checks."""
from fractions import Fraction as F
from hashlib import sha256
from random import Random

import frontier as fr
import loss_sketch as ls


def refused(arg,decoder=ls.unpack):
    try:
        decoder(arg)
    except ValueError:
        return
    raise AssertionError("accepted invalid input")


def damage(patch, index, val):
    data = bytearray(patch[:-ls.CHECK])
    data[index] ^= val
    return data+sha256(data).digest()


def main():
    rng = Random(209930)
    done = checks = 0
    for g in range(1,9):
        for _ in range(11):
            k = rng.randrange(1,512)
            m = 64*(g-1)+rng.randrange(1,65)
            table = [[(rng.randrange(11),rng.randrange(11)) for _ in range(2)]
                     for _ in range(g)]
            c = ls.grouped_coefficients(table,ls.UNIT)
            raw = ls.pack(m,k,*c)
            assert ls.unpack(raw)==(m,k,*c) and len(raw)<=ls.fixed_bytes(m,k)
            data = [fr.evaluate(table,j) for j in range(1<<g)]
            for s,f,mask in data:
                assert ls.evaluate(*c,mask)==(f*ls.UNIT,s*ls.UNIT)
                checks += 1
            pts = []
            for row in sorted(data):
                if not pts or pts[-1][1]>row[1]:
                    pts.append(row)
            for b in [pts[0][0]-1,pts[0][0],pts[-1][0],F(pts[0][0]+pts[-1][0],2)]:
                for mean in (False,True):
                    got = ls.solve(raw,b,mean)
                    ref = fr.at(fr.hull(pts) if mean else pts,b,mean)
                    assert (ref is None)==(got["status"]=="infeasible")
                    if ref:
                        assert F(got["first"])==ref[0]
                        for x in got["modes"]:
                            s,f,_ = data[int(x["mask"],0)]
                            assert (s,f)==(F(x["second"]),F(x["first"]))
                    done += 1
    print("exhaustive mask losses",checks,"budget checks",done)
    for m,k in [(1,1),(65,3),(4864,896),(128,4864)]:
        g,a,b = ls.dimensions(m,k)
        vals = [(1<<a)-1]*2
        changes = [((1<<(b-1))-1)*ls.STEP*((-1)**i) for i in range(2*g)]
        raw = ls.pack(m,k,vals,changes)
        assert len(raw)==ls.fixed_bytes(m,k) and ls.unpack(raw)==(m,k,vals,changes)
    print("tight format lengths",4)
    z = ls.pack(65,10,[0,0],[0]*4)
    assert ls.unpack(z)==(65,10,[0,0],[0]*4)
    for bad in [b"",z[:-1],z+b"0",damage(z,0,1),damage(z,ls.HEADER.size,128),
                damage(z,ls.HEADER.size+1,1),damage(z,15,1),
                ls.pack(65,10,[0,0],[-ls.STEP]*4)]:
        refused(bad)
    for m in [-1,4,True]:
        refused(m,lambda x:ls.evaluate([0,0],[0]*4,x))
    print("malformed refusals",11)


if __name__=="__main__":
    main()
