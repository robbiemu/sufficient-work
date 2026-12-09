"""Exact small fixtures and conservative analytic inequalities for proof.md."""
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import product


def cold_sum(length):
    return sum((F(1, 2 ** (3 * j.bit_length() + 3))
                for j in range(1, length + 1)), F())


def positive_fixture():
    # j.bit_length() equals ceil(log2(j+1)) for every positive integer.
    assert cold_sum(1023) == F(1, 48) * (1 - F(1, 4**10))
    B = F(12) + F(1, 48)
    # Use exp(1)<3 and all one/two-sided log payments <11.
    # exp(11)>2*16100 follows already from a truncated exact series.
    from math import factorial
    assert sum((F(11**i, factorial(i)) for i in range(17)), F()) > 32200
    assert B * 2 + 11 < 36
    found = 4096
    D0 = found + 1
    C = b = 36
    # kl(36||75)>11 is equivalent to exp(28) > (75/36)^36.
    assert sum((F(28**i, factorial(i)) for i in range(46)), F()) > F(75, 36)**36
    # Thus u(36)<75; using one-sided ell(0)=0 gives Dlo=D0.
    Dhi = D0 + b + 75
    # Upper(36,1)<84 follows by checking its defining quadratic with
    # y=sqrt(84). The right-hand side of the isolated square is positive.
    diff = F(84 - C) - F(11, 3)
    assert diff > 0 and diff**2 > 2 * 11 * 84
    # The vector radius with Ghi=84 and L=11 is strictly below 51.
    assert (51 - F(2 * 11, 3))**2 > 2 * 84 * 11
    numerator = 51 + b + (Dhi - D0)
    assert F(numerator, D0)**2 < F(1, 400) * F(D0, Dhi)
    assert F(b, found + b) < F(1, 40)
    assert F(12, D0 + 12) > F(1, 401)
    return dict(ordinary_bound=str(B), missing_mass=b, missing_count=C,
                lost_pool_HT_fraction=float(F(b, found + b)),
                dense_output_radius=float(F(numerator, D0)),
                tolerance_times_RMS_floor=0.05 * float(F(D0, Dhi))**0.5)


def exposed_minimum_fixture():
    # Exact conditional laws for t=log(2), common rates [1,2,3].
    # tau=1/2, w/tau [2,3/4,7/8]. At row 0, the heavy HT/τ is two.
    rates = [1, 2, 3]
    p = [F(2), F(3, 4), F(7, 8)]
    a = [1 - F(1, 2**r) for r in rates]
    # Enumerate the distribution of the normalized true omitted HT.
    law = {}
    for winner, rate in enumerate(rates):
        pr = []
        for i in range(len(rates)):
            if p[i] >= 1:
                pr.append(F(1))
            elif i == winner:
                pr.append(F(p[i] >= a[i]))
            else:
                pr.append(max(F(), (p[i] - a[i]) / (1 - a[i])))
        for bits in product([0, 1], repeat=len(rates)):
            prob = F(rate, sum(rates))
            lost = F()
            for hit, full, cutoff in zip(bits, p, pr):
                prob *= cutoff if hit else 1 - cutoff
                if hit:
                    lost += max(F(1), full)
            law[lost] = law.get(lost, F()) + prob
    law = {k: z for k, z in law.items() if z}
    assert law == {F(2): F(1, 6), F(3): F(5, 6)}

    # Another node with tiny mass has a nontrivial latent-winner q cap.
    # Its sole possible winner lies at index 0 with probability 1/6.
    p = [F(1, 2), F(1, 32), F(1, 32)]
    q = min(1, sum(p) * max(rates) / (sum(rates) * a[-1]))
    real = sum((F(rate, sum(rates)) for rate, pi, ai in zip(rates, p, a)
                if pi >= ai), F())
    assert real == F(1, 6) <= q == F(9, 28) < 1
    return dict(conditional_HT_law={str(k): str(z) for k, z in law.items()},
                optional_winner_probability=str(real), optional_winner_bound=str(q))


def failures():
    getcontext().prec = 30
    single = F(1, 64)
    selection = 1 - (1 - single)**512
    assert selection > F(9996, 10000) and single < F(1, 20)
    assert F(4) > 1  # one missed heavy has HT/τ=4
    return dict(selected_miss_probability=float(selection),
                untouched_one_row_probability=float(single),
                HT_over_tau_of_single_heavy=4)


if __name__ == "__main__":
    print(positive_fixture())
    print(exposed_minimum_fixture())
    print(failures())
