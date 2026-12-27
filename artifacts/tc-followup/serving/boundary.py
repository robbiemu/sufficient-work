"""An exponential family under the same grid. Keep all replays small."""
from fractions import Fraction as F
from hashlib import sha256
from struct import pack, unpack

import service as s

K, U = 896, s.ls.UNIT


def decoded(values, divisor, cap):
    step = max(map(abs, values))/divisor or F(1)
    # All the scales below are exactly representable without under/overflow.
    assert step == F(unpack(">e", pack(">e", float(step)))[0])
    return [step*min(cap, max(-cap, round(t/step))) for t in values]


def family(g, active=None):
    if active is None:
        active = g
    assert 1 <= active <= min(g,20)
    rows = []
    for i in range(g):
        d = F(2)**(i-4) if i<active else F(0)
        w = [7*d, F(7,8)*d]
        row = []
        for t in (0,1):
            cell = []
            for a in (7,8):
                weight = decoded(w,a,7)[t]
                costs = []
                for b in (127,128):
                    x, = decoded([F(127)], b, 127)
                    err = 8*U*(127*w[t]-x*weight)**2
                    assert err.denominator==1
                    costs.append(int(err))
                cell.append(costs)
            row.extend([cell]*4)
        rows.append(row)
    return rows


def truth(g):
    # Use /7 selection bits for the index. One weight bit instead encodes /8.
    c = 32*127**2*(U//256)
    total = (4**g-1)//3
    for bits in range(1<<g):
        on = sum(4**i for i in range(g) if bits >> i & 1)
        off = total-on
        first = c*49*off//64
        second = min(c*on//64, c*(49*off+120**2*on)//(1024**2))
        yield second,first,(1<<g)-1-bits


def rejected(fn, value):
    try:
        fn(value)
    except ValueError:
        return
    raise AssertionError("unexpected acceptance")


def controls():
    zeros = [[[[0,0],[0,0]] for _ in range(8)]]
    t = s.compact(64,K,zeros,[0,0])
    c = s.pack_front(64,K,[(0,0,0)])
    for buf in (t,c):
        rd = s.load(buf,s.bs.Meter())
        assert rd.query(-1) is None and rd.query(0)==rd.query(F(1,3))==(0,0,0,0)
        rejected(rd.query,0.)
        for bad in (buf[:-1],buf+b"_",b"Q"+buf[1:]):
            rejected(lambda b:s.load(b,s.bs.Meter()),bad)
    def sign(b):
        return b + sha256(b).digest()
    rejected(s.unpack_front,sign(c[:-32]+b"\0"))
    rejected(s.unpack_front,sign(c[:-33]+b"\x80"))
    rejected(s.cells,sign(t[:-35]+b"\1\0\0"))
    rejected(s.unpack_front,s.frame(s.FRONT,64,K,2,[0,0,1,1],[0,1]))
    rejected(s.unpack_front,t)
    rejected(s.cells,c)
    try:
        s.load(t,s.bs.Meter(limit=0))
    except s.bs.Stop:
        pass
    else:
        raise AssertionError("cap not enforced")
    print("zero/tie, query type, integrity, framing, order and stop controls passed")


def main():
    controls()
    print("groups knots table_bytes frontier_bytes sufficient_bound")
    for g in range(1,9):
        dims = 64*g,K
        z = family(g)
        t = s.compact(*dims,z,[0,0])
        reference = list(truth(g))
        pts = s.solved(z,[0,0],s.bs.Meter())
        assert [(y,x,k % (1<<g)) for y,x,k in pts] == reference
        c = s.pack_front(*dims,pts)
        for buf in (t,c):
            reader = s.load(buf,s.bs.Meter())
            assert reader.points == pts
            for j,(y,x,w) in enumerate(reference):
                reply = reader.query(F(y,U))
                assert reply[:3] == (F(x,U),F(y,U),w)
                assert s.bs.direct(z,*reply[2:])==(x,y)
                assert reader.query(F(3*y+1,3*U)) == reply
                left = reader.query(F(3*y-1,3*U))
                if j:
                    v,u,m = reference[j-1]
                    assert left[:3] == (F(u,U),F(v,U),m)
                else:
                    assert left is None
        bound = s.predict(z,[0,0])
        assert len(c)<=bound
        assert (len(c)<len(t)) == (g<=4)
        print(g,len(pts),len(t),len(c),bound)
    big = family(76,20)
    assert s.predict(big,[0,0]) is None
    assert 2**20 > s.bs.STATES
    print("76 tiles with 20 active exceed the point cap by proof, search omitted")


if __name__ == "__main__":
    assert __debug__
    main()
