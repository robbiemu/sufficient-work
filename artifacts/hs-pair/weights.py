"""Run python3 -B artifacts/hs-pair/weights.py for spikes.md and focus.md.

Small fixtures check identities outside the asymptotic hypotheses. The large
case evaluates bounds only, without constructing the flip set or the tables.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial


def chi(y, j):
    return (-1)**((y & j).bit_count() % 2)


def walsh(z, y):
    return sum(chi(y, j)*v for j, v in enumerate(z))


def spikes():
    weights = [8, 4] + [1]*14
    mu = F(sum(weights), 16)
    heavy = [y for y, w in enumerate(weights) if w > 2*mu]
    assert heavy == [0, 1]
    for s in product((-1, 0, 1), repeat=2):
        u = list(s) + [F(-s[j % 2], 7) for j in range(2, 16)]
        assert all(walsh(u, y) == 0 for y in heavy)
        assert max(map(abs, u[2:])) <= F(1, 7)

    # Scale x by five and the objective by 16*25 for the exhaustive loop.
    x5 = [3]*10 + [-5]*6
    assert all(walsh(x5, y) == 0 for y in heavy)

    def cost(z):
        energy = sum(weights[y]*walsh(z, y)**2 for y in heavy)
        distance = sum((5*a-b)**2 for a, b in zip(z, x5))
        return 25*energy + sum(weights)*distance

    best = F(min(map(cost, product((-1, 1), repeat=16))), 400)
    nearest = F(cost([1]*10 + [-1]*6), 400)
    # Independent rounding has P(+1)=4/5 on the first ten sites.
    total = sum(cost(z + (-1,)*6)*4**z.count(1)
                for z in product((-1, 1), repeat=10))
    expected = F(total, 400*5**10)
    assert (best, nearest, expected) == (F(19, 2), F(53, 5), F(76, 5))
    print("extensions 9 words 65536 minimum", best, "nearest", nearest, "mean", expected)


def focus():
    h = 5
    z = [chi(j >> 2, j & 3) for j in range(16)]
    negative = [j for j, v in enumerate(z) if v == -1]
    assert len(negative) == 6
    shifted = [chi(h, j)*v for j, v in enumerate(z)]
    for y in range(16):
        assert walsh(z, y) == 4*z[y]
        assert walsh(shifted, y) == 4*z[y ^ h]
        if y:
            assert sum(chi(y, j) for j in negative) == -2*z[y]

    # Five toy flips isolate a peak. Only the tensor identity is at issue.
    flipped = [-v if j in negative[:5] else v for j, v in enumerate(z)]
    tensor = [a*b for a in flipped for b in z]
    for shift in (0, h):
        word = [chi(shift << 4, j)*v for j, v in enumerate(tensor)]
        spectrum = [walsh(word, y) for y in range(256)]
        for y, value in enumerate(spectrum):
            assert value == walsh(flipped, (y >> 4) ^ shift)*4*z[y & 15]
        peak = max(map(abs, spectrum))
        assert [j for j, v in enumerate(spectrum) if abs(v) == peak] == [
            16*shift + i for i in range(16)]
    print("Walsh 16 shift", h, "negative sites", len(negative), "tensor peaks 16 per table")


def bounds():
    root, ratio, theta = 2**31, 2**47, F(1, 10**5)
    n = root**2
    t = theta*root // 8
    alpha = F(t, root)
    assert t == 2684 and theta/9 <= alpha <= theta/8
    assert F(1, root-1) < F(1, 4) and (1+2*alpha)**2 < 1+theta
    gap = (1+2*alpha)**2 - (1+alpha)**2
    assert gap >= 2*theta/9
    # Positive Taylor terms bound exp(t/32/120) from below and imply ln 2 < .7.
    x = F(t, 32*120)
    assert x < F(7, 10) and sum(x**i/factorial(i) for i in range(7)) > F(2011, 1000)
    assert 2*n*1000**120*10**18 < 4*2011**120
    assert F(t*(t-1), n-root) < F(2, 10**12)
    d = ratio*n*n
    assert 8*d == 2**174
    assert ratio >= 10**12*174*F(7, 10)
    assert ratio*theta**2/9 >= F(100, 9)*174*F(7, 10)
    print("n 2^62 B/n 2^47 flips", t, "tail < 4e-18 collision < 2e-12")


if __name__ == "__main__":
    spikes()
    focus()
    bounds()
