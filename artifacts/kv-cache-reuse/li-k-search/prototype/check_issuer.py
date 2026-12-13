"""Exact finite-law checks for the fixed-threshold certificate.

This is an independent finite check, not an implementation of the geometric
candidate index. Rational weights permit complete enumeration of the Bernoulli
law. Values are exact finite BF16 numbers. No empirical frequency is treated as
a probability guarantee.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import sys


ROOT = Path(__file__).resolve().parents[1]
DYADIC = ROOT.parent / "rolling-pilots/length-scaled-regions/dyadic"
sys.path.insert(0, str(DYADIC))
from terminal import fp32_word  # Independently checked existing emitter.


def fp32_exact(word):
    sign = -1 if word >> 31 else 1
    exponent, mantissa = divmod(word & 0x7fffffff, 1 << 23)
    assert exponent < 255
    if exponent == 0:
        return sign * F(mantissa, 1 << 149)
    return sign * F((1 << 23) + mantissa) * F(2) ** (exponent - 150)


def squared(vector):
    return sum(x*x for x in vector)


def add_weighted(weights, values):
    return tuple(sum(w*v[j] for w, v in zip(weights, values))
                 for j in range(len(values[0])))


def emitted(ratio):
    words = tuple(fp32_word(x.numerator, x.denominator) for x in ratio)
    result = tuple(fp32_exact(w) for w in words)
    # A separate, local neighbor certificate checks each returned word. Testing
    # its two adjacent magnitudes is enough in the ordered finite FP32 lattice.
    for target, word, answer in zip(ratio, words, result):
        magnitude = word & 0x7fffffff
        sign = word & 0x80000000
        for neighbor in (magnitude-1, magnitude+1):
            if 0 <= neighbor <= 0x7f7f0000:
                alternative = fp32_exact(sign | neighbor)
                assert abs(answer-target) <= abs(alternative-target)
                if abs(answer-target) == abs(alternative-target):
                    assert magnitude % 2 == 0
    return result


def check_case(name, weights, values, retained, tau):
    weights = tuple(map(F, weights))
    values = tuple(tuple(map(F, v)) for v in values)
    retained = frozenset(retained)
    n = len(weights)
    assert n and len(values) == n and max(weights) == 1
    assert all(w > 0 for w in weights)
    tau = F(tau)
    pool = tuple(i for i in range(n) if i not in retained)
    probabilities = tuple(min(F(1), weights[i]/tau) for i in pool)
    D = sum(weights)
    N = add_weighted(weights, values)
    o = tuple(x/D for x in N)
    M2 = sum(w*squared(v) for w, v in zip(weights, values))/D
    p = n.bit_length()+21
    quantum = F(1, 1 << p)
    eta = F(1, 1024)
    # The extra downward quantum allows the full claimed two-quantum loss.
    lower = tuple(max(F(0), (int(w/quantum)-1)*quantum) for w in weights)
    total_probability = F(0)
    expected_D = F(0)
    expected_N = [F(0) for _ in N]
    variance_D = F(0)
    expected_Z2 = F(0)
    good_probability = F(0)
    zero_probability = F(0)
    output_fail_probability = F(0)
    masks = 0
    good_masks = 0
    rounded_masks = 0
    for bits in product((0, 1), repeat=len(pool)):
        probability = F(1)
        selected = set(retained)
        for i, bit, chance in zip(pool, bits, probabilities):
            probability *= chance if bit else 1-chance
            if bit:
                selected.add(i)
        if probability == 0:
            continue
        masks += 1
        ideal = tuple(weights[i] if i in retained else
                      max(weights[i], tau) if i in selected else F(0)
                      for i in range(n))
        used = tuple(lower[i] if i in retained else
                     max(lower[i], tau) if i in selected else F(0)
                     for i in range(n))
        loss = tuple(a-b for a, b in zip(ideal, used))
        assert all(0 <= e <= min(w, 2*quantum)
                   for e, w in zip(loss, weights))
        assert sum(loss) < eta*eta*D
        assert sum(e*e/w for e, w in zip(loss, weights)) < eta*eta*D
        Dh, Dt = sum(ideal), sum(used)
        Nh, Nt = add_weighted(ideal, values), add_weighted(used, values)
        assert squared(tuple(a-b for a, b in zip(Nh, Nt))) <= eta*eta*D*D*M2
        Z = tuple(a-Dh*b for a, b in zip(Nh, o))
        Z2 = squared(Z)
        good = Dh >= F(3, 4)*D and Z2 <= D*D*M2/(64*64)
        total_probability += probability
        expected_D += probability*Dh
        for j, x in enumerate(Nh):
            expected_N[j] += probability*x
        variance_D += probability*(Dh-D)**2
        expected_Z2 += probability*Z2
        if Dt == 0:
            zero_probability += probability
            issued = (F(0),)*len(N)
            assert not good or M2 == 0
        else:
            exact = tuple(x/Dt for x in Nt)
            issued = emitted(exact)
            rounded_masks += 1
            if good:
                coefficient = (F(1, 64)+eta+eta*eta)/(F(3, 4)-eta*eta)
                assert squared(tuple(a-b for a, b in zip(exact, o))) <= coefficient**2*M2
        error2 = squared(tuple(a-b for a, b in zip(issued, o)))
        if good:
            good_probability += probability
            good_masks += 1
            assert error2 < F(48, 1000)**2*M2 or error2 == M2 == 0
        if error2 > M2/400:
            output_fail_probability += probability
        if M2 == 0:
            assert issued == (F(0),)*len(N)
    formula_variance = sum(weights[i]*(tau-weights[i])
                           for i in pool if weights[i] < tau)
    formula_Z2 = sum(weights[i]*(tau-weights[i]) *
                     squared(tuple(x-y for x, y in zip(values[i], o)))
                     for i in pool if weights[i] < tau)
    assert total_probability == 1
    assert expected_D == D and tuple(expected_N) == N
    assert variance_D == formula_variance <= tau*D
    assert expected_Z2 == formula_Z2 <= tau*D*M2
    if M2:
        assert 1-good_probability <= (16+4096)*tau/D
    return dict(name=name, n=n, masks=masks, good_masks=good_masks,
                rounded_masks=rounded_masks, mass=str(total_probability),
                variance_D=str(variance_D), expected_Z2=str(expected_Z2),
                good_probability=str(good_probability),
                zero_denominator_probability=str(zero_probability),
                output_fail_probability=str(output_fail_probability))


def run():
    minimum = F(1, 1 << 133)
    maximum = F(255)*(1 << 120)
    fixtures = [
        ("signed_cancellation", [1, F(2, 7), F(1, 3), F(1, 16), F(7, 8)],
         [(3, -1), (-3, 2), (0, -2), (8, 0), (-1, 1)], [0], F(1, 2)),
        ("all_light", [1, F(2, 3), F(1, 7), F(1, 16)],
         [(1, 1), (-1, 0), (4, -4), (0, 0)], [], 4),
        ("zero_values", [1, F(1, 3), F(1, 19)],
         [(0, 0), (0, 0), (0, 0)], [], 2),
        ("extreme_bf16", [1, F(1, 3), F(1, 5), F(1, 32), F(1, 1 << 90)],
         [(maximum, -maximum), (-maximum, maximum), (minimum, 0),
          (0, -minimum), (maximum, minimum)], [0, 1], F(1, 2)),
        ("rare_value", [1, 1, 1, 1, 1, 1],
         [(0, 0)]*5+[(minimum, 0)], [0], 2),
        ("coefficient_underflow", [1, 1, F(1, 1 << 90)],
         [(1, -1), (-1, 1), (1, 0)], [2], 4),
        ("theorem_scale_tiny_tail", [1, F(1, 3), F(1, 1 << 60)],
         [(1, -1), (2, 0), (maximum, minimum)], [0], F(1, 1 << 17)),
        ("constant_values", [1]*6,
         [(minimum, -maximum)]*6, [], 2),
        ("all_heavy_lower_coefficients", [1, F(1, 3), F(1, 7), F(2, 9)],
         [(maximum, minimum), (-maximum, -minimum),
          (maximum, -minimum), (-maximum, minimum)], [0], F(1, 1 << 17)),
    ]
    cases = [check_case(*case) for case in fixtures]
    # Independent sharp rounding example: average one minimum BF16 value
    # among 2^17 equally weighted rows; its exact FP32 tie rounds to zero.
    n = 1 << 17
    o = minimum/n
    M2 = minimum*minimum/n
    assert fp32_word(o.numerator, o.denominator) == 0
    assert o*o/M2 == F(1, 1 << 17)
    # Validate all constants using rational upper bounds; no binary64 sqrt.
    bound = 2*(F(1, 64)+F(1, 1024)+F(1, 1 << 20))/(F(3, 4)-F(1, 1 << 20))+F(1, 350)
    assert bound < F(48, 1000) < F(1, 20)
    assert F(1, 1 << 17) < F(1, 350)**2
    failure = F(4112*33, 16*(1 << 18))
    assert failure == F(8481, 262144) < F(1, 20)
    return dict(kind="exact finite probability enumeration", cases=cases,
                masks=sum(c["masks"] for c in cases),
                good_masks=sum(c["good_masks"] for c in cases),
                sharp_rounding_error_squared_over_M2=str(o*o/M2),
                issued_error_over_M_upper=str(bound),
                call_failure_upper=str(failure))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    receipt = run()
    target = Path(__file__).with_name("issuer-check.json")
    if sys.argv[1:] == ["--write"]:
        target.write_text(json.dumps(receipt, indent=2)+"\n")
    elif sys.argv[1:]:
        raise SystemExit("usage: check_issuer.py [--write]")
    elif target.exists():
        assert json.loads(target.read_text()) == receipt
    print(json.dumps(receipt, indent=2))
