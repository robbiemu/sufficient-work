"""Small independent witnesses for fixed 16-of-64 centered-update tests."""
from collections import defaultdict
from fractions import Fraction as Q
from math import inf, nextafter
from pathlib import Path
import sys
import traceback

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "span"))
import measure_rays as rays
import paid
import screen as old
import checked_screen as checked


assert __debug__
rho, e = Q(4, 5), Q(1, 1024)
first, second = range(16), range(1, 17)
c, d = tuple(tuple(Q(i in ids) - Q(1, 4) for i in range(64)) for ids in (first, second))
args = ([[0]*4]*64, [0]*64, np.eye(4), e)
raw, fixed = old.Gram(*args), checked.Gram(*args)


def failures():
    for x, z, gap in [(141., 112.8, 49609964645253120), (43., 34.4, 30258559996395520)]:
        v = x, x, z
        assert Q(z) / Q(x) - rho == -Q(1, gap)
        result = raw.decide(first, second, v)
        if x == 141:
            assert result["box"] == "guaranteed" and result["bound"] > 0
        else:
            assert result["exact"]["answer"] == "guaranteed"
        assert fixed.decide(first, second, v)["box"] == "adverse"
        assert fixed.exact(c, d, v)[0]["answer"] == "adverse"
        assert fixed.support(c, d, 1., v) == -rho * Q(x) / gap
    r = Q(9, 16)
    v = Q(1), r*r, rho*r - Q(2)**-60
    assert raw.support(c, d, float(r), v) > 0
    assert fixed.support(c, d, float(r), v) == -(2-rho*(r+1/r))*Q(2)**-59
    print("Three raw false positives reproduced and corrected")


def around(threshold):
    z = float(threshold)
    return nextafter(z, -inf), z, nextafter(z, inf), threshold


def verify(bank, v, r, gap, bound):
    # These fixtures force the optimal scalar to be r.
    expected = "adverse" if gap < 0 else "guaranteed"
    expected_box = "guaranteed" if bound > 0 else "adverse" if gap < 0 else "unknown"
    answer, trial = bank.exact(c, d, v)
    assert trial == r and answer["answer"] == expected
    value = bank.support(c, d, float(r), v)
    assert type(value) is Q and value == bound
    decision = bank.decide(first, second, v)
    assert decision["exact"] == answer and decision["box"] == expected_box


def boundaries():
    count = 0
    for x in (5, 43, 141):
        for r in (Q(9, 16), Q(1), Q(7, 4)):
            for z in around(rho*r*x):
                gap = Q(z) - rho*r*x
                v = float(x), float(r*r*x), z
                verify(fixed, v, r, gap, 2*(2-rho*(r+1/r))*gap)
                count += 1
    # Both switching residuals are unit vectors. Their antipodal choice
    # attains the adverse angle. The common winner projects to either 0 or 4.
    for p in (0, 4):
        n, dots = [0]*64, [[0]*4 for _ in range(64)]
        n[0] = n[16] = 1
        n[1], dots[1][0] = p*p, p
        bank = checked.Gram(dots, n, np.diag([1., 0., 0., 0.]), e)
        common = Q(9*p*p, 16)
        center = rho*(16 + common + 1) - common + 1
        # The switching rows also pay for uncertainty in their zero dots.
        error = e*(Q(36, 25) + 3*Q(4, 25)*common + Q(3*p, 25))
        for threshold in (center, center + error/rho):
            for z in around(threshold):
                gap = Q(z) - center
                verify(bank, (16., 16., z), Q(1), gap, rho*gap - error)
                count += 1
    print("Exact decisions and rational support matched", count, "boundary calls")


def diagnostics():
    v = 1., 1., 1.
    out = fixed.decide(first, second, v)
    assert Q(out["bound"]) > fixed.support(c, d, 1, v) == Q(4, 25)
    assert Q(out["exact"]["margin_lb"]) > Q(2, 5)
    v = 5, 5, 4 + Q(2)**-1100
    out = fixed.decide(first, second, v)
    assert fixed.support(c, d, 1, v) == rho*Q(2)**-1100
    assert out["box"] == "guaranteed" and out["bound"] == out["exact"]["margin_lb"] == 0
    t = 2.**1023
    assert fixed.support(c, d, 1., (t, t, -t)) == -Q(36, 25)*Q(t)
    try:
        fixed.decide(first, second, (t, t, -t))
    except OverflowError as exc:
        assert "float(bound)" in traceback.extract_tb(exc.__traceback__)[-2].line
    else:
        raise AssertionError("expected diagnostic overflow")
    print("Inherited upward rounding, underflow and overflow reproduced")


def callers():
    for h in around(Q(13, 5))[:3]:
        mat = np.eye(68)
        mat[0, 0] = mat[16, 16] = h
        table = paid.positive(mat)
        v = paid.moments(*table, (c, d))
        delta = Q(h) - 1
        x, z = 12 + 5*delta/8, 11 - 3*delta/8
        assert all(type(t) is Q for t in v) and v == (x, x, z)
        target = z >= rho*x
        assert paid.classify(table, first, second) == target
        assert raw.decide(first, second, v) == fixed.decide(first, second, v)
        assert (raw.decide(first, second, v)["box"] == "guaranteed") == target
        terms = rays.moments(table, 65535, 131070, True)
        assert terms == tuple(t/256 for t in v)
        assert rays.report(terms) == (.8, target)
    print("Three nearby synthetic paid tables and ray reports matched rational signs")

    # Force first and second with strict cutoff gaps for the head and full.
    groups = np.repeat((np.eye(68)/64)[None, :, :], 15, axis=0)
    groups[0] *= 16
    groups[1] *= 35
    groups[1, 0, 0] = groups[1, 16, 16] = 2.6 - 29/64
    groups[0, :16, 64] = groups[0, 64, :16] = 1/128
    groups[1, 0, 64] = groups[1, 64, 0] = -1/128
    groups[1, 16, 64] = groups[1, 64, 16] = 1/128
    full = groups.sum(0)
    a, b = [paid.p.order(paid.p.score(g, "single")) for g in (groups[0], full)]
    assert set(a[:16]) == set(first) and set(b[:16]) == set(second)
    assert paid.p.compare(a, b, full)["cos"] == .8
    assert not paid.classify(paid.positive(full), first, second)
    try:
        paid.batch(groups, defaultdict(float))
    except AssertionError as exc:
        frame = traceback.extract_tb(exc.__traceback__)[-1]
        assert frame.name == "batch" and "assert ok == classify(" in frame.line
    else:
        raise AssertionError("expected disagreement guard")
    print("Synthetic paid batch stopped at its exact consistency guard")


if __name__ == "__main__":
    failures()
    boundaries()
    diagnostics()
    callers()
