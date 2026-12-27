"""Small regressions for the measured combined screen's domain."""
from fractions import Fraction as Q
from pathlib import Path
import sys
import traceback

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"probes"))
import checked_screen as safe
from certify import certify
from uncertain import combined, up

assert __debug__
a, b = range(16), range(1, 17)


def expect(exc, f, source):
    try:
        f()
    except exc as failure:
        frames = traceback.extract_tb(failure.__traceback__)
        assert any(source in frame.line for frame in frames)
        return
    raise AssertionError("expected the measured revision to stop")


def rounding():
    x, delta = Q(2, 3), Q(1, 3*2**44)
    y = x+delta
    assert y == Q(11728124029611, 2**44)
    assert up(x)-up(y) == Q(1, 2**41) > 9*delta > up(delta)**2
    v = (9*delta/16,)*3
    assert up(v[0]**2) == v[0]
    dots = [[Q(1, 2),0,0,0]]+[[0]*4]*63
    gram = [[1,0,0,0]]+[[0]*4]*3
    for e in (Q(1, 1024), (1+4*delta)/(1+4*up(x))):
        h = safe.Gram(dots, [x]+[0]*63, gram, e)
        assert h.ok
        prior = Q(9,400)*(1+4*delta-e*(1+4*up(x)))
        answer = certify(h, a, a, v)
        if e == Q(1, 1024):
            assert answer["lower"] == prior > 0
        else:
            assert prior == 0 and answer["answer"] == "unknown"
        for fee in (up(delta)**2, 9*delta):
            joint = Q(9,400)*(1+4*delta-e*(1+4*up(y)+4*fee))
            assert joint > prior
        expect(AssertionError, lambda:combined(h, [delta]+[0]*63, [0]*4, a, a, v),
               "max(val-full-entry,val-full-aggregate)<=base")
    print("rounded price reversal reproduced at the study tolerance and at zero old support")


def reporting():
    eye = [[int(i == j) for i in range(4)] for j in range(4)]
    h = safe.Gram([[0]*4]*64, [0]*64, eye, Q(1,1024))
    for x,exc,line in ((2.**1023, OverflowError, "float(bound)"),
                       (Q(2)**-16000, ValueError, "center=str(val)")):
        n = [x]+[0]*15+[x]+[0]*47
        v = x,x,-x
        assert certify(h, a, b, v)["answer"] == "unknown"
        expect(exc, lambda:combined(h, n, [0]*4, a, b, v), line)
    print("combined diagnostic overflow and rational decimal conversion limit reproduced")
    out = combined(h, [0]*64, [0]*4, a, b, (1,1,1))
    assert out["entry"] and out["aggregate"]
    print("infeasible visible inputs illustrate the caller's consistency obligation")


if __name__ == "__main__":
    rounding()
    reporting()
