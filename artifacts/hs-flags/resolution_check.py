"""Exact scalar controls for resolution.md. Run with python3 -B.

Gray answers can be adversarial, including at calibration. Track all possible
centers on sampled inputs. The real-interval argument is separate.
"""

from fractions import Fraction
from itertools import product
from math import prod


def levels(T, batches):
    length = (16*T).bit_length()-1
    b = min(length, batches)
    return [(2*T*128) >> (i*length//b) for i in range(b+1)]


def grid(lo, hi, R):
    step = R//16
    assert R % 16 == 0 and (hi-lo) % step == 0
    return range(lo, hi+1, step)


def calibration(T, a):
    # Absolute anchor a/(4T). Earlier answers may all be clear.
    return [h for h in (1 << i for i in range(1, (2*T).bit_length()))
            if 4*T < h*a < 16*T]


def track(T, a, v, batches, h):
    # All centers, v and interval radii in units of 1/128.
    R = levels(T, batches)
    estimates = {0}
    for old, new in zip(R, R[1:]):
        if h*128 <= new:
            assert abs(v) <= new
            continue
        fresh = set()
        for prev in estimates:
            lo, hi = max(-h*128, prev-old), min(h*128, prev+old)
            assert lo <= v <= hi
            forced = False
            for target in grid(lo, hi, new):
                # Divide (6) by tau. At equality the conventions matter.
                numerator = 8*h*a*abs(v-target)
                denominator = 4*T*new
                forced |= numerator <= denominator
                if numerator < 2*denominator:
                    assert 4*abs(v-target) < new
                    fresh.add(target)
            assert forced
        assert fresh
        estimates = fresh
    assert max(abs(v-x) for x in estimates) <= 16
    return len(estimates)


def checks():
    cases, worst = 0, 0
    for T in (4, 16, 64):
        for a in range(4, 4*T+1, 3):
            limit = 4*T*128//a
            V = {-limit, -(limit//2)+1, -1, 0, 1, limit//2, limit}
            H = calibration(T, a)
            assert H
            for v, b, h in product(V, (1, 2, 4, 16), H):
                worst = max(worst, track(T, a, v, b, h))
                cases += 1
    assert calibration(16, 8) == [16]
    assert track(8, 17, Fraction(128, 17), 1, 2) == 8
    return cases, worst


def masking():
    # Adapt each batch of questions to the surviving interval.
    t0 = Fraction(1, 256)
    tau = Fraction(1, 2**32)
    count = 0
    for sizes in product(range(1, 4), repeat=3):
        if prod(1+2*q for q in sizes) >= 1+1/(2*t0):
            continue
        history = []
        l, r = -Fraction(1, 2), Fraction(1, 2)
        for q in sizes:
            old = r-l
            ask = []
            for i in range(q):
                a = (-1)**i*8*tau
                center = l+(2*i+1)*old/(2*q)
                center = Fraction(round(2**16*center), 2**16)
                d = -a*center/t0
                assert abs(d)+abs(a) <= 1
                ask.append((a, d))
            atoms = [(l, r)]
            for a, d in ask:
                for s in (-1, 1):
                    c = (s*3*tau/2-d*t0)/a
                    nxt = []
                    for left, right in atoms:
                        if left < c-t0:
                            nxt.append((left, min(right, c-t0)))
                        if c+t0 < right:
                            nxt.append((max(left, c+t0), right))
                    atoms = nxt
            l, r = max(atoms, key=lambda interval: interval[1]-interval[0])
            assert r-l+2*t0 >= (old+2*t0)/(1+2*q)
            for a, d in ask:
                history.append((a, d, abs(a*(l+r)/2+d*t0) > 3*tau/2))
        assert l < r
        x = (l+r)/2
        for a, d, bit in history:
            for u in (Fraction(k, 16) for k in range(-16, 17)):
                value = abs(a*(x+t0*u)+d*t0)
                assert value > tau if bit else value < 2*tau
        count += 1
    return count


if __name__ == "__main__":
    print("calibrated cases and maximum choices at the end", checks())
    print("adaptive masking histories", masking())
