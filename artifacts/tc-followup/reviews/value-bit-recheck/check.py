"""Internal audit of the fixed-bank value count. Python 3.11 with assertions."""

from fractions import Fraction as F
from math import comb, factorial, floor
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / d) for d in (
    "interfaces/value-bit", "interfaces", "reviews/price-challenge")]
import capacity
import sample
import values
import replay


G, R = 76, 52*76
S = 52 << 93
D = S >> 16
P, Y, V = F(15533, 512), F(967, 64), F(7, 64)
U = P - F(1, 128)
p, q = F(63, 64), F(127, 64)
H = U + 4*p*Y + 12*q*V
A = [F(1, 4096), F(1, 128), F(1)] + [p]*4 + [q]*12
B = [0]*3 + [F(36*13*127, 128*8)]*16
f = [F(256, 832)]*2 + [F(347, 832)]*17
offset = (A[0]+A[1])*P
M = (1 << 77) + F(2*S*347, 832)*sum(A)
assert M.denominator == 1
M = int(M)
L = M-1-2*D


def endpoints(x, upper):
    """Write the two filling rules as clipped affine functions of x."""
    def clip(v, half):
        return min(half, max(-half, v-half))

    z = (-P if x < H-offset else P) if upper else F(0)
    y = x+H-(A[0]+A[1])*z
    if upper:
        four = [clip(y/p-2*i*Y, Y) for i in range(4)]
        twelve = clip((y-8*p*Y)/(12*q), V)
        single = clip(y-8*p*Y-24*q*V, U)
    else:
        single = clip(y, U)
        twelve = clip((y-2*U)/(12*q), V)
        four = [clip((y-2*U-24*q*V)/(4*p), Y)]*4
    t = [z, z, single, *four] + [twelve]*12
    assert sum(a*v for a, v in zip(A, t)) == x
    return t


def piece(left, right, upper):
    # Use both included endpoints. Subtract the discrete quadratic correction
    # from the trapezoid and use one fixed allocation order for this piece.
    count = (right-left)*S
    assert count.denominator == 1 and count > 1
    start, last = endpoints(left, upper), endpoints(right-F(1, S), upper)
    avg = [(x+y)/2 for x, y in zip(start, last)]
    assert avg == endpoints((left+right-F(1, S))/2, upper)
    common = sum((x*x+y*y)/2 - (y-x)**2*(count-2)/(6*(count-1)) + b*(x+y)
                 for x, y, b in zip(start, last, B))
    c = [2*(b+m) for b, m in zip(B, avg)]
    total = sum(a*v for a, v in zip(A, f))
    before = free = F(0)
    for j in sorted(range(19), key=lambda j: c[j]/A[j], reverse=upper):
        width = A[j]*f[j]/total
        free += c[j]*f[j]*(1-2*before-width)
        before += width
    assert before == 1
    forced = sum(w*v for w, v in zip(c, f))
    return common, ((G-1)*free+forced)/G


def lower():
    # Reserve the weighted fourth inputs at columns 13 and 14.
    sites = 1 << 77
    for a in A[:2]:
        step = a*91*(1 << 81)
        assert step.denominator == 1 and step <= sites
        sites += 512*step
    C = 2*S*sum(a*v for a, v in zip(A, f))
    assert sites+C == M and max(A)*91*(1 << 81) <= sites
    assert 2*D < C < L and 2600*(L-C+2*D) < L
    fine = (1 << 21) + (254 << 19)
    assert 257 << 19 <= fine and fine + 256*257*255*(1 << 12) >= 1 << 36
    cuts = {-H, H, H-offset, -H+2*U, -H+2*U+24*q*V}
    for origin in (-H-offset, -H+offset):
        cuts.update(origin+2*i*p*Y for i in range(5))
        cuts.add(origin+8*p*Y+24*q*V)
    cuts = sorted(x for x in cuts if -H <= x <= H)
    assert all((x*S).denominator == 1 for x in cuts)
    common = free = F(0)
    for left, right in zip(cuts, cuts[1:]):
        t0, j0 = piece(left, right, False)
        t1, j1 = piece(left, right, True)
        common += (right-left)*(t1-t0)/(2*H)
        free += (right-left)*(j1-j0)/(2*H)
    assert len(cuts)-1 == 15
    assert (floor(1000*common), floor(1000*free)) == (7057383, 251730)
    width = floor(1199+common+free-27)
    assert width == 8481
    shifts = int(2*H*S)
    N = shifts*G*L**(G-1)*width*R*(1 << 80)
    print("Shifts, ordinary words and width", shifts, L, width)
    print("Common and private lower means in millionths", floor(10**6*common), floor(10**6*free))
    return N*N


def regression():
    a0 = 12*F(7, 4096)**2+F(7, 32)**2
    rest = (11*32*G*F(1, 16) + 38*(64*F(3, 10)+F(9, 100)))/R
    assert a0+rest < 1
    print("Early high-row allowance and combined bound", a0, a0+rest)
    words = [D]*(G-1)+[M-1-D]
    lo, hi = endpoints(F(0), False), endpoints(F(0), True)
    for t in (0, 1):
        for _, codes in capacity.bank(t)[:13]:
            for _, _, w7, w8 in capacity.rows(0)[11:13]:
                assert all(capacity.dot(w, codes) == 0 for _, w in (w7, w8))
    for k in (0, 1, 512):
        ideal = [x+(y-x)*F(k, 512) for x, y in zip(lo, hi)]
        pair, early = [], []
        for task in (0, 1):
            raw = sample.source(task, 0, words, ideal, k == 512)
            table = replay.losses(raw, task, G)
            gains = replay.gains(table)
            assert gains[:-1] == [gains[0]]*(G-1)
            assert gains[-1]-gains[0] == (1-2*task)*32*L
            pair.append((sum(a for a, _ in table), gains))
            sq = sum(m*capacity.dot(w, col)**2 for i in range(G)
                     for m, w, _, _ in replay.weighted_rows(i)[11:13] for col in raw[:13])
            early.append(F(sq, R << 88))
        assert 0 <= early[0] == early[1] <= a0
        if not k:
            base, start = pair, early[0]
        for (a, x), (b, y) in zip(pair, base):
            assert x == y and (a-b) % 256 == 0
        assert values.decode(values.encode(pair)) == values.canonical(pair)
        assert values.c.decode(values.c.encode(pair)) == tuple(pair)
        print("Step, normalized early square and change on both tasks", k, early[0], early[0]-start)
        assert early[0]-start == {0: 0, 1: -F(1188060381, 163208757248),
                                  512: -F(244125, 39845888)}[k]


def upper():
    caps = []
    for t in (0, 1):
        data = capacity.public_geometry(t)
        assert data == values.c.pk.geometry(t, G)
        _, z0, z1, h0, h1, k, _ = data
        minimum = k+z0+h0 if not t else -(k+z1+h1)
        assert minimum > 80192465 << 88
        assert G*(h1-h0) < (G*1277318 << 88) < 2*minimum
        caps.append(capacity.aggregate_cap(t, data))
        assert caps[t] == values.c.model(t).radix
    n, c = (h1-h0)//32+1, (z1-z0)//32
    # Spend the whole public loss grid on each repeated sorted word.
    repeated = comb(n+G-1, G)-comb(n, G)
    repeated += c*(comb(n+G-2, G-1)-comb(n-1, G-1))
    ceiling = caps[0]*(caps[1]//factorial(G)+(repeated << 138))
    sorted_code = caps[0]*values.second().radix
    assert sorted_code < 1 << 15559
    print("Sorted codec over 2^15559, trillionths up", -((-sorted_code*10**12) >> 15559))
    return ceiling, caps[0]*caps[1]


if __name__ == "__main__":
    assert __debug__
    regression()
    squared = lower()
    value, paired = upper()
    for name, orbit, bits, cap in (("Value", factorial(G), 15559, value), ("Paired", 1, 15928, paired)):
        limit = orbit << (bits-1)
        assert limit < squared <= orbit*cap <= 2*limit
        print(name, "lower / 2^(bits-1) down and upper / 2^bits up, trillionths",
              squared*10**12//limit, -((-cap*10**12) >> bits))
