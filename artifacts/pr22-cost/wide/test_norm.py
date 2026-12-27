"""Exercise a sparse activation outlier, cancellation and the limits of the cut."""
import sys

import numpy as np

from norm_split import CheckedEngine, EXACT, DIGIT_MAX, recut
from test_products import _table, _compare, _check_codes


def check(lib, kernel=None):
    # A larger shift is needed for the high-digit sum, even though the
    # first candidate already fits the per-coordinate limit.
    assert recut(np.full(1024,2.**40),15)[0] == 16
    # The largest permitted digit mass and one tick more.
    m = (EXACT-1)//DIGIT_MAX
    for mass in (m, m+1):
        q,r = divmod(m, 1 << 25)
        row = np.array([1 << 51]*q + [r << 26, (mass-m) << 26],np.float64)
        result = recut(row,26)
        assert (result is not None) == (mass==m)
    # Force shift 26. The high digit passes but the remainders fail.
    assert recut(np.array([1 << 51]+[1 << 25]*513,np.float64),26) is None
    k = 18944
    w = np.zeros((64,k), np.float32)
    x = np.zeros_like(w)
    w[:, :7] = [1, 1, -1, 2, -2, 2.**-20, -1.5]
    x[:, :7] = [1, -1, 2.**-32, -1, 1, -1, 0]
    x[0,3:6] = 0
    x[34,2] = -2.**-44
    # Truncation preserves the dot and all maxima in these cases. All
    # weight coordinates outside the retained block are exactly zero.
    def truth():
        return _table(w[:,:16].copy(),x[:,:16].copy())
    table = truth()
    report = {}
    for name in ("repair","compact"):
        engine = CheckedEngine(lib,kernel,name)
        a,b = engine.weights(w),engine.inputs(x)
        z = _compare(engine,a,b,table,"both",None,("bounds","exact"))["exact"]
        assert z["route"]==name
        assert len(z["recuts"])==2 and all(t["success"] for t in z["recuts"])
        assert sum(len(t["cuts"]) for t in z["recuts"])==64
        _check_codes(a)
        _check_codes(b)
        for i in (0,1,34):
            for t in (b.hi[i],b.lo[i]):
                assert int(np.abs(t).sum())*DIGIT_MAX < EXACT
        j = _compare(engine,a,b,table,"second",1,("exact",))["exact"]
        assert not j["recuts"] and j["route"]==name
        report[name] = [t["cuts"][0] for t in z["recuts"]]
    # Row 0 needs 53 lifted bits. Its nearest passing neighbor needed
    # only 52. The other half is still available by itself.
    x[0,2] = 2.**-45
    engine = CheckedEngine(lib,kernel,"repair")
    for reason in ("too many bits","too much mass"):
        if reason=="too much mass":
            x[0] = 1
            x[0,2] = -2.**-44
        a,b = engine.weights(w),engine.inputs(x)
        ref = truth()
        z = _compare(engine,a,b,ref,"first",None,("exact",))["exact"]
        assert z["route"]=="dyadic" and z["reason"]=="digits"
        assert z["recuts"]==[dict(cuts=[],success=False)]
        y = _compare(engine,a,b,ref,"second",None,("exact",))["exact"]
        assert y["route"]=="repair" and y["recuts"][0]["success"]
        report[reason] = z["route"]
    return report


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(check(sys.argv[1]))
