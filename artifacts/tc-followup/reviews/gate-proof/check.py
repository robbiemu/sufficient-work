"""Independent small controls for the deterministic gate. No panel inputs."""
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "gate"))
import angles
import replay
import rule
import summary


def sign_radical(a, b, d):
    """Sign of a + b sqrt(d) using integer comparisons."""
    if b < 0:
        return -sign_radical(-a, -b, d)
    if a >= 0:
        return int(a > 0 or b*d > 0)
    return (b*b*d > a*a) - (b*b*d < a*a)


def at_most(a, z, y, k):
    """Check (a + sqrt(z))/sqrt(y) <= k, including negative numerators."""
    s = sign_radical(a, 1, z)
    if s <= 0 <= k:
        return True
    if k <= 0 <= s:
        return False
    return s*sign_radical(a*a+z-k*k*y, 2*a, z) <= 0


def endpoints():
    m = 1 << 192
    count = 0
    for a, d, v in product([*range(-7, 8), -m, m], [*range(1, 8), m+1],
                           [*range(8), m]):
        k = rule.ceil_ratio(a, d)
        assert at_most(a, 0, d, k) and not at_most(a, 0, d, k-1)
        u = rule.maximum(a, d, v, "free", None)
        x = v*d+max(a, 0)**2
        assert u >= 0 and u*u*d >= x and (u == 0 or (u-1)**2*d < x)
        c = rule.maximum(a, d, v, "cap", d)
        if a > 0 and v*d <= a*a:
            assert c == u
        else:
            assert not at_most(a, v*d, 2*d, c-2)
        for r in [*range(10), d, m-1]:
            f = rule.maximum(a, d, v, "fixed", r)
            assert at_most(a, v*r, d+r, f) and not at_most(a, v*r, d+r, f-2)
            assert at_most(a, v*r, d+r, u)
            if r <= d:
                assert at_most(a, v*r, d+r, c)
            count += 1
    print("Signed endpoint cases", count)


def encode(scores):
    return [rule.rankkey(k, i) for i, k in enumerate(scores)]


def families():
    # Four rows at the cut. Shift four fixed winners out of the proxy to
    # test the 12-hit boundary using the same independent realizations.
    variable = range(14, 18)
    S = set(range(16))
    T = S.difference(range(4)).union(range(18, 22))
    grid = list(combinations_with_replacement(range(-1, 2), 2))
    draws = 0
    for i, box in enumerate(product(grid, repeat=4)):
        l, h = zip(*box)
        def full(x):
            return [2]*14+list(x)+[-2]*46
        lo, hi = encode(full(l)), encode(full(h))
        expected = set()
        for x in product(*(range(a, b+1) for a, b in box)):
            scores = full(x)
            order = sorted(range(64), key=lambda j: (-scores[j], j))
            expected.add(frozenset(order[:16]))
            draws += 1
        listed = list(rule.family(lo, hi))
        assert len(listed) == len(expected) and set(listed) == expected
        assert rule.decoded(lo, hi) == (listed[0] if len(expected) == 1 else None)
        for proxy in (S, T):
            hits = min(len(proxy & f) for f in expected)
            assert rule.orders(lo, hi, proxy) == (hits >= 12, hits == 16)
        if i % 37 == 0:
            # Exhaust all purchase subsets for one realized set of replies.
            paid = encode(full([(a+b)//2 for a, b in box]))
            for proxy, target in ((S, 16), (T, 12)):
                costs = []
                for subset in product([False, True], repeat=4):
                    chosen = {j for j, take in zip(variable, subset) if take}
                    worst = [paid[j] if j in chosen else lo[j] if j in proxy else hi[j]
                             for j in range(64)]
                    if len(proxy.intersection(rule.top(worst)[:16])) >= target:
                        costs.append(len(chosen))
                assert replay.hindsight(proxy, (lo, hi), (paid, paid), target) == min(
                    costs, default=65)
    # Choose two from 23. Each low extra can only join the one mandatory row.
    for extra in (3, 4):
        lo = encode([2]*14+[0]+[-2]*(22+extra)+[-3]*(27-extra))
        hi = encode([2]*14+[1]*23+[-1]*extra+[-3]*(27-extra))
        cases = rule.family(lo, hi)
        if extra == 3:
            assert len(set(cases)) == 256
        else:
            assert cases is None
    print("Boxes, realizations and list boundaries", i+1, draws, 256, 257)


def gram(x, y):
    return sum(a*a for a in x), sum(b*b for b in y), sum(a*b for a, b in zip(x, y))


def interpolate(visible, hidden, L, R, W, p, q, t):
    """Recover the minimum from objective samples, without using G or its entries."""
    zero = (0, 0)
    def axis(j, length):
        return (length, 0) if j == 0 else (0, length)
    def value(c, w):
        x = visible[0]+tuple(a+b-d for a, b, d in zip(hidden[0], c, w))
        y = visible[1]+tuple(a+b+3*d for a, b, d in zip(hidden[1], c, w))
        X, Y, Z = gram(x, y)
        penalty = min(t*(sum(a*a for a in c)-r*r) for r in (L, R))
        return 10*p*q*Z-4*(p*p*X+q*q*Y)+penalty
    A = (value((1, 0), zero)+value((-1, 0), zero))//2-value(zero, zero)
    if A <= 0:
        return False
    def minimum(w):
        # Multiply the common-displacement minimum by 4A.
        slopes = [(value(axis(j, 1), w)-value(axis(j, -1), w))//2 for j in range(2)]
        return 4*A*value(zero, w)-sum(s*s for s in slopes)
    # The remaining quadratic is isotropic and concave on the switched ball.
    # Its sphere restriction is affine. Reconstruct its minimum from four values.
    pairs = [(minimum(axis(j, W)), minimum(axis(j, -W))) for j in range(2)]
    center = sum(pairs[0])
    assert center == sum(pairs[1]) and center <= 2*minimum(zero)
    return center >= 0 and center**2 >= sum((a-b)**2 for a, b in pairs)


def witnesses():
    yes = total = 0
    for vis, hid, bounds, scale, t in product(
            [((9, 3), (10, 2)), ((1, 0), (-1, 0)), ((5, 0), (4, 3))],
            [((0, 0), (0, 0)), ((2, 1), (-1, 3)), ((-2, 1), (-4, 2))],
            [(0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, 2), (8, 10, 1)],
            [(1, 1), (1, 2), (2, 1), (3, 2), (1, 3), (5, 3)],
            [-13, -2, -1, 0, 1, 8, 64]):
        args = (*bounds, *scale, t)
        accepted = angles.witness(gram(*vis), gram(*hid), *args)
        assert accepted == interpolate(vis, hid, *args)
        total += 1
        yes += accepted
    assert 0 < yes < total
    assert angles.free_test(100, 225, 120, 0, 0)  # s = 3/2
    assert not angles.free_test(100, 225, 119, 0, 0)
    for x in (35, 36):
        assert angles.free_test(x, x, x, 0, 1) == (x == 36)
    assert angles.refine((1, 1, -1), (0, 0, 0), 10, 10, 1)
    assert not angles.refine((1, 1, -1), (0, 0, 0), 0, 10, 1)
    for z in (-20, 19, 20):
        assert angles.refine((25, 25, z), (0, 0, 0), 0, 0, 0) == (z == 20)
    print("Multiplier trials and approvals", total, yes)


UNIT = 1 << 192


def pilot(h, u, p, v, mode="fixed"):
    visible = [[UNIT*x*y for x in h] for y in h]
    scores = [(UNIT*x*p, UNIT*x*x) for x in h]
    radii = [UNIT*x*x for x in u] if mode == "fixed" else None
    state = rule.Pilot(visible, scores, UNIT*v*v, mode, radii)
    def reply(i, previous):
        assert tuple(state.done) == previous and i not in previous
        return (UNIT*(h[i]*p+u[i]*v), UNIT*u[i]**2, [UNIT*u[i]*u[j] for j in previous])
    return state, reply


def panels():
    h = [1]*17+[-1]*47
    S = frozenset(range(16))
    F = S.difference([15]).union([16])
    for x, mode in ((1, "fixed"), (-1, "fixed"), (128, "free")):
        u = [1]*15+[0, x]+[0]*47
        state, reply = pilot(h, u, 1, 1, mode)
        for i in range(64):
            if i != 16:
                state.buy(i, reply)
        assert state.S == S and set(rule.family(state.lo, state.hi)) == {S, F}
        assert state.angle(S) == 2 and state.angle(F) == (0 if x == 128 else 2)
        state.buy(16, reply)
        assert rule.decoded(state.lo, state.hi) == (S if x < 0 else F)
        if x == 128:
            assert 94**2+(45-x)*(45+3*x) < 0
        else:
            state, reply = pilot(h, u, 1, 1)
            result = state.run(reply)
            assert result["when"]["tight"] == 0 and result["when"]["decode"] > 0
    # Sixteen true outsiders win. One switched row and a much longer common
    # outsider are unpaid. A lower bound on the latter is crucial here.
    h = [1]*16+[-1]*48
    u = [0]*16+[1]*16+[0]*31+[-1000]
    state, reply = pilot(h, u, 1, 10)
    for j in range(63):
        if j != 31:
            state.buy(j, reply)
    switched = frozenset(range(16, 32))
    vis, _, hd = state.dots(switched)
    assert vis == tuple(UNIT*x for x in gram((96,), (-32,))) and hd == UNIT*60**2
    assert state.angle(switched) == 1
    assert state.angle(frozenset([*range(4), *range(16, 28)])) == 0  # zero visible F
    part = [[UNIT*x*y for y in h+[1]] for x in h+[1]]
    full = [[a+UNIT*x*y for a, y in zip(row, u+[10])] for row, x in zip(part, u+[10])]
    bad = replay.simulate(part, full, 1, "cap")
    assert bad == {"violations": 1} and all(summary.cost(bad, t) == 64 for t in summary.TESTS)
    print("Two possible sets, unrestricted failure, bounded refinement and cap fallback passed")


def ties():
    # Equal visible scores. The full scores are 4 or 5, ordered by ID within tier.
    for extra in (0, 1):
        u = [3]*12+[0]*(42-extra)+[3]+[0]*extra+[3]*9
        state, reply = pilot([4]*64, u, 5, 0)
        assert sum(x > y for i, x in enumerate(u) for y in u[i+1:]) == 504+extra
        decision = state.run(reply)["when"]
        assert decision["rank"] == (None if extra else 0)
        assert decision["tight"] is None
    # All exact scores tie. A visible zero can hide a nonzero full update.
    for u in ([0]*64, [3]*16+[-3]*48):
        state, reply = pilot([4]*64, u, 5, 0)
        decision = state.run(reply)["when"]
        assert decision["exact"] == decision["decode"] == 0 and decision["tight"] is None
        state, reply = pilot([4]*64, u, 5, 0)
        ids = list(range(16))
        assert state.baseline(reply) == ((0, ids), (16, ids))
    # Equal irrational scores remain overlapped even after all replies.
    state, reply = pilot([1]*64, [1]*64, 1, 0)
    answer = state.run(reply)
    assert len(state.done) == 64 and answer["when"]["decode"] is None
    assert summary.cost(answer, "decode") == 64
    print("Kendall 504 and 505, ties, vanishing updates and paid overlap passed")


if __name__ == "__main__":
    assert __debug__
    endpoints()
    families()
    witnesses()
    panels()
    ties()
