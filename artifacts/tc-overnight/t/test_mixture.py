"""Small integer endpoint examples and pre-ranking tests including ties."""
from itertools import product, combinations
from fractions import Fraction as F
from collections import Counter
from mixture import Score, precheck, outcomes, actual_side, sgn


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def score(q, x, y):
    z = q, x, y
    return Score.from_gram([[dot(a,b) for b in z] for a in z])


def brute(q, x, y, n):
    def key(i):
        mix = tuple((n-1-i)*a+i*b for a,b in zip(x,y,strict=True))
        r = dot(q, mix)
        return F(r*abs(r), dot(mix,mix))
    return sorted(range(n), key=key, reverse=True)


def checks():
    asc = score((0,1), (1,0), (0,1))
    desc = score((1,0), (1,0), (0,1))
    peak = score((1,1), (1,0), (0,1))
    valley = score((-1,-1), (1,0), (0,1))
    const = score((0,0,1), (1,0,0), (0,1,0))
    assert len({v.signature() for v in (asc, desc, peak, valley, const)}) == 5
    for a,b in ((peak, asc), (peak,desc), (valley,peak), (peak,peak), (asc,desc)):
        gate = precheck(a,b)
        out = outcomes(a,b,gate)
        print(a.signature()[0], b.signature()[0], gate["sides"], "overlap", out["overlap"],
              "tau", round(out["tau"],5), "centered", out["centered"])
    assert valley.side(65,16) == 0
    assert peak.side(65,16) == -1
    deflection = score((1,0), (1,-1), (3,1))
    assert deflection.signature()[1] == peak.signature()[1] == F(1,2)
    assert peak.compare(0,1) == 0 and deflection.compare(0,1) < 0
    # A strict reversal at the same turn and orientation.
    assert deflection.compare(F(1,4),1) == 0
    assert peak.compare(F(1,5),1) > 0 and deflection.compare(F(1,5),1) < 0
    assert score((1,0), (1,-1), (1,1)).signature() == peak.signature()
    for a in ([[1,1,1],[1,1,1],[1,1,1]], [[1,2,2],[2,1,0],[2,0,1]],
              [[0,0,0],[0,1,0],[0,0,1]], [[1,1,0],[0,1,0],[0,0,1]]):
        try:
            Score.from_gram(a)
        except ValueError:
            continue
        raise AssertionError(a)
    # Exact keys from the vectors directly, independent of shape and side formulas.
    tests, groups, curves = 0, Counter(), {}
    grid = [v for v in product(range(-2,3), repeat=2) if any(v)]
    for x, y in combinations(grid,2):
        if x[0]*y[1] == x[1]*y[0]:
            continue
        for q in grid[::3]:
            s = score(q,x,y)
            groups[s.signature()[0]] += 1
            for n in (2,3,4,5,8,11):
                order = brute(q,x,y,n)
                assert order == s.order(n)
                for k in range(1,n):
                    assert actual_side(order,k) == s.side(n,k)
                    tests += 1
            # Equal weak orders inside a signature, including ties.
            raw = [dot(q, ((10-i)*x[0]+i*y[0], (10-i)*x[1]+i*y[1])) for i in range(11)]
            mix = [tuple((10-i)*a+i*b for a,b in zip(x,y)) for i in range(11)]
            keys = [F(u*abs(u),dot(m,m)) for u,m in zip(raw,mix)]
            relations = tuple(sgn(a-b) for a,b in combinations(keys,2))
            assert curves.setdefault(s.signature(),relations) == relations
    print("signatures",len(curves),"shape counts",sorted(groups.items()),"side tests",tests)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    checks()
