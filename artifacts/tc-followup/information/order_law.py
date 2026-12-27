"""Check the length condition and the two-row orientation counterexample."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import common as cp

ROOT = Path(__file__).resolve().parent
PIN = "208c6c9ddfe93f6258313f2f53ab9c472ac1f82ef403e41606df0e060ee89cbb"


def example():
    # A hidden center -2 e, switched offset plus/minus one in the visible part.
    # The two common radii are 6 and 2. Use a regular simplex in dimension 9.
    # Give the simplex 99% mass, independently mixing in 1% uniform on the sphere.
    # A revealed direction has dot z with e. The next sphere of radius s about
    # that shifted center meets both regions iff (s-3)^2 < m^2 < (s+3)^2.
    def crosses(r,s,z):
        m = 4+r*r-4*r*z
        assert m not in ((s-3)**2,(s+3)**2)
        return (s-3)**2<m<(s+3)**2
    for z in (F(1),F(-1,9)):
        assert crosses(6,2,z)==(z==1)
        assert not crosses(2,6,z)
    assert F(99,1000)>F(1,100)
    print("ambiguity probability, large first at least 99/1000, small first at most 1/100")


def headroom(t):
    """Greatest h guaranteed by the all-complements polygon check."""
    v = [t["variance"][i] for i in t["order"]]
    assert v==sorted(v,reverse=True) and min(v)>0
    s = 0
    maximum = cp.ceilroot(v[0])
    for j,y in enumerate(reversed(v[1:]),1):
        s += isqrt(y)
        if s>=maximum:
            return len(v)-1-j
    return 0


def main():
    example()
    wire = (ROOT/"common.json").read_bytes()
    assert sha256(wire).hexdigest()==PIN
    data = json.loads(wire)
    stats = []
    for (z,g),source in zip(cp.r.cases(),data["panels"],strict=True):
        if not source["rows"]:
            continue
        mat,_,sha = cp.sw.read_numerical(z,g)
        assert z["idx"]==source["idx"]
        paid = cp.Paid([mat[i][i] for i in range(64)],[row[64:] for row in mat])
        for v in source["rows"]:
            prof = cp.Profile(paid,v["a"],v["b"])
            assert v["order"]==prof.common
            t = dict(variance=prof.V,order=prof.common)
            h = headroom(t)
            last = len(prof.common)
            assert h<last
            stopped = len(v["chain"])-1
            stats.append((last,h,stopped))
    print("requests",len(stats),"active rows",sum(t for t,h,j in stats))
    print("positive horizons",sum(t-1 for t,h,j in stats),"covered",sum(h for t,h,j in stats))
    print("stop within certified horizons",sum(j<=h for t,h,j in stats))
    print("length-only regret ceiling",sum(t-h-1 for t,h,j in stats))
    print("histogram",dict(sorted(Counter(t-h-1 for t,h,j in stats).items())))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
