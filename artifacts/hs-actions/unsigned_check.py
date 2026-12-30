"""Run python3 -B artifacts/hs-actions/unsigned_check.py.

Exact finite checks for code.md. Exhaust search histories for all targets at
d=4 and five at d=16 with H=16. Separately sample the normalization bounds
at a large order. No circuit, conditioning, decoding or asymptotic work check.
"""

from fractions import Fraction
from functools import lru_cache
from math import isqrt


def histories(d, target):
    H = 16
    unit = 4*H  # One integer tick is 1/(4H) in the search.
    limit = d*d*unit
    depth = (8*d*d).bit_length()-1
    rounds = 8*depth
    g = target*unit

    @lru_cache(None)
    def moves(z, r, budget):
        assert -limit <= z <= limit and H <= r <= 2*limit and r % H == 0
        old = max(r, abs(g-z))
        terminal = r == H and abs(g-z) <= 2*r
        out = set()

        def add(p, s, spoiled):
            if spoiled and not budget:
                return
            wrong = (p+unit//2)//unit != target
            # 2^F = 2*limit*r/old^2. Cross multiply the potential bounds.
            left, right = s*old**2, r*max(s, abs(g-p))**2
            if spoiled:
                assert 128*left >= right
            elif terminal:
                assert left >= right and not wrong
            else:
                assert left >= 2*right
            out.add(((p, s, budget-spoiled), wrong))

        # An index can win cleanly iff no earlier acceptance was forced
        # and this one is allowed. Either answer is legal in the gray band.
        forced = False
        for j in range(-2*H, 2*H+1):
            p = max(-limit, min(limit, z+j*(r//H)))
            add(p, max(H, r//2), forced or 4*abs(g-p) >= r)
            forced |= H*abs(g-p) <= r
        if not forced:
            assert abs(g-z) > 2*r
        add(z, min(2*limit, 2*r), forced)
        return out

    if g == 0:
        # At the root either of two gray centers can win before the forced one.
        assert {p for (p, _, _), _ in moves(0, 2*limit, 0)} == {
            j*(2*limit//H) for j in (-3, -2, -1)}

    # Keep the most wrong records reaching each state and remaining budget.
    costs = {(0, 2*limit, depth//4): 0}
    for _ in range(rounds):
        nxt = {}
        for state, count in costs.items():
            for dest, wrong in moves(*state):
                nxt[dest] = max(nxt.get(dest, 0), count+wrong)
        costs = nxt
    worst = max(costs.values())
    assert worst <= depth+8*(depth//4) < rounds//2  # Both middle records are correct.
    assert any((z+unit//2)//unit != target for z, _, _ in costs)
    moves.cache_clear()
    return worst


def attenuation():
    # Sample constants only. Test every scale at both endpoints of (4).
    d, C0, B, H = 2**256, 1000, 1024, 32768
    b = (4*d).bit_length()-1
    q = 1 << (4*b-1).bit_length()
    R = 1
    while R < 16*b:
        R *= 4
    M = 4*q*q*d*R
    assert isqrt(M)**2 == M
    tau = Fraction(1, (2*B*B*M)**3)
    factor = 4*d*d*R
    scales = (8*d*d).bit_length()
    for a in range(scales):
        r = Fraction(2*d*d, 1 << a)
        gamma = H*tau*factor*isqrt(M)/r
        assert gamma.numerator == 1 and Fraction(1, d**4) < gamma < 1
        assert (1 << R) % gamma.denominator == 0
        for t in (Fraction(1, C0*isqrt(M)), Fraction(1, isqrt(M))):
            assert t*gamma*(r/H)/factor <= tau
            assert t*gamma*(r/4)/factor >= 2*tau
    return scales


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for d, targets in [(4, range(-16, 17)), (16, (-256, -1, 0, 1, 256))]:
        worst = max(histories(d, g) for g in targets)
        depth = (8*d*d).bit_length()-1
        print(f'd={d}, {len(targets)} targets, budget {depth//4}, '
              f'max {worst}/{8*depth} wrong records, last record can fail')
    print(attenuation(), 'scales at d=2^256, both normalization endpoints')
