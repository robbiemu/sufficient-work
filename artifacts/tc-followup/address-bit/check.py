"""Sharp one-bit library cost over all feasible second budgets."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"fixed-menu"))
from check import SIZE, UNIT, rows, hull, interval, run


def prices(ps,hard):
    """Yield loss overhead, second index, support index and tail penalty."""
    x0,y0,_ = ps[0]
    hs = hull(ps)
    yield F(y0-ps[-1][1]),0,0,y0-ps[-1][1]
    for j,(x,y,_) in enumerate(ps[1:],1):
        tail = y-ps[-1][1]
        if hard:
            u = j-1
            loss = F(y0-ps[u][1])
        else:
            dx,dy = x-x0,y0-y
            def num(t):
                b,a,_ = ps[hs[t]]
                return (y0-a)*dx-dy*(b-x0)
            l,r = 0,len(hs)-1
            while l<r:
                q = (l+r)//2
                if num(q)<num(q+1):
                    l = q+1
                else:
                    r = q
            u = hs[l]
            loss = F(num(l),dx)
            assert loss>=0 and (u<=j or loss<=tail)
        yield max(loss,F(tail)),j,u,tail


def direct(ps,j,hard):
    x0,y0,_ = ps[0]
    x,y,_ = ps[j]
    def serve(b):
        if b>=x:
            return F(y)
        if hard:
            return F(y0)
        return y0-F((y0-y)*(b-x0),x-x0)
    return max(serve(b)-a for b,a,_ in ps)


def small():
    n = 0
    for xs in combinations(range(6),4):
        for ys in combinations(range(7),4):
            ps = list(zip(xs,ys[::-1],range(4)))
            for hard in (True,False):
                for d,j,u,tail in prices(ps,hard):
                    assert direct(ps,j,hard)==d
                    n += 1
    print("synthetic pair costs checked",n)
    ps = [(0,4,0),(1,3,1),(2,1,2),(3,0,3)]
    assert list(prices(ps,False))[1]==(3,1,2,3)
    print("extended chord maximum beyond the stored pair, tail dominates")
    ps = [(0,8,0),(1,3,1),(2,2,2),(3,0,3)]
    assert min(prices(ps,False))[:2]==(2,2)
    assert direct(ps,3,False)==F(7,3)
    assert min(prices(ps,True))[:2]==(3,1)


def main():
    small()
    for name,size in SIZE.items():
        ps = rows(name)
        print(name,"one entry",str(F(ps[0][1]-ps[-1][1],UNIT)),"bytes",size)
        for hard in (True,False):
            rule = "hard" if hard else "mean"
            result = min(prices(ps,hard))
            d,j,u,tail = result
            assert d>0 and j>0 and direct(ps,j,hard)==d
            hs = hull(ps)
            assert interval(ps,hs,j,0) is None
            assert sum(v==d for v,*_ in prices(ps,hard))==1
            allowed = set(hs)
            vertex_cost = min(v for v,k,*_ in prices(ps,hard) if k in allowed)
            assert vertex_cost>d
            print("unique row, strictly unsupported, vertices only",f"{float(vertex_cost/UNIT):.9f}")
            baseline = direct(ps,len(ps)-1,hard)
            print(name,rule,"pairs",len(ps)-1,"second row",j,"support check",u,
                  "full hull vertex",j in hull(ps),"bytes",2*size)
            print("minimax",d/UNIT,"tail",F(tail,UNIT),"two extremes",baseline/UNIT)
            print("rounded",*(f"{float(v/UNIT):.9f}" for v in
                              [F(ps[0][1]-ps[-1][1]),d,F(tail),baseline]))
            # Independent comparison using the previous fixed-allowance oracle.
            _,win = run(name,d/UNIT,rule)
            _,lose = run(name,(d-1)/UNIT,rule)
            assert len(win)==2 and len(lose)>2
            print("at optimum and one loss tick below",len(win),len(lose))


if __name__=="__main__":
    assert __debug__
    main()
