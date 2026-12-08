"""Independent finite-rational minimum laws and first-level certificate."""
from fractions import Fraction as F
from itertools import product
from functools import reduce
from operator import mul
from decimal import Decimal as D, getcontext


def prod(items):
    return reduce(mul, items, F(1))


def verify_conditional_laws():
    checks = 0
    for rate in [(1, 1, 1), (1, 2, 4), (4, 1, 3)]:
        # t = log(2), so the lower endpoint of U is exactly rational.
        a = [1 - F(1, 2**v) for v in rate]
        for p in product([F(1, 256), F(1, 8), F(1, 2), F(3, 4),
                          F(15, 16), F(1), F(2), F(4)], repeat=3):
            heavy = [i for i in range(3) if p[i] >= 1]
            light = [i for i in range(3) if p[i] < 1]
            q = min(F(1), sum(p) * max(rate) / (sum(rate) * max(a)))
            real_q = sum((F(rate[i], sum(rate)) for i in light if p[i] >= a[i]), F())
            assert real_q <= q
            for z in [F(11, 10), F(2), F(3)]:
                cond = []
                for winner in range(3):
                    prob = {}
                    for i in light:
                        if i == winner:
                            prob[i] = F(p[i] >= a[i])
                        else:
                            prob[i] = max(F(0), (p[i] - a[i]) / (1 - a[i]))
                    hit_mgf = z**int(sum(p[i] for i in heavy))
                    hit_mgf *= prod(1 + prob[i] * (z - 1) for i in light)
                    cond.append(hit_mgf)
                true_mgf = sum(cond[i] * rate[i] for i in range(3)) / sum(rate)
                full_product = z**int(sum(p[i] for i in heavy))
                full_product *= prod(1 + p[i] * (z - 1) for i in light)
                assert true_mgf <= full_product * (1 + q * (z - 1))
                # full_product <= exp(sum(p) * (z - 1)) follows by log(z)<=z-1.
                assert all(bound <= z * full_product for bound in cond)
                checks += 1
    return checks


def verify_extra_child_information():
    # Hidden winner belongs to first two rows; both are certain winning hits
    # for uniform minimum thresholds in the interval below.
    probs = [F(1,8), F(1,8), F(1,256), F(1,256)]
    flo, fhi = F(3,25), F(1,8)
    assert min(probs[:2]) >= fhi and max(probs[2:]) < flo
    worst_q = sum(probs) / (len(probs) * flo)
    assert sum(probs) + worst_q < 1
    return sum(probs) + worst_q


def fixture():
    getcontext().prec = 50
    two = D(2)
    one = D(1)
    n = D(4097)
    raw = D(36)
    beta = one / D(16100)
    L_one, L_two = (one/beta).ln(), (two/beta).ln()
    # Invert the KL inequality using a monotone bracket above the count.
    lo, hi = raw, raw + D(100)
    for _ in range(140):
        mid = (lo + hi) / two
        kl = raw*(raw / mid).ln() - raw + mid
        if kl >= L_two:
            hi = mid
        else:
            lo = mid
    dhi = n + raw + hi
    root = (two*L_one).sqrt()
    g = ((root + (root*root + 4*(raw + L_one/3)).sqrt()) / two)**2
    zeta = (two*g*L_two).sqrt() + two*L_two/3
    radius = (zeta + raw + (dhi-n)) / n
    rms_gate = D('0.05')*(n/dhi).sqrt()
    assert radius < rms_gate
    B = D(577)/48
    rho = B / (n + B)
    direct = 2*rho
    assert (n/(n+B)).sqrt() * D('0.05') > direct
    return [float(t) for t in (L_one,L_two,hi,g,zeta,radius,rms_gate,rho,direct)]


if __name__ == '__main__':
    print('rational MGF checks', verify_conditional_laws())
    print('invalid partial-child mean <=', verify_extra_child_information())
    print('full-tape and deterministic fixture', fixture())
