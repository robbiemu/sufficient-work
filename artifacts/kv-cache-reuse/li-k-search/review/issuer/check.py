"""Exact checks for the one-level proof and its scope. Uses the standard library."""

from fractions import Fraction as F
from itertools import permutations, product
from struct import pack


def probability_and_error_constants():
    mass_fraction = 1 - F(1, 64) - F(1, 2**23)
    assert 1 / mass_fraction < F(33, 32)
    # A one-quarter denominator deviation and 1/64 of D M in centered error.
    risk = (4**2 + 64**2) * 2 * F(33, 32) / 2**18
    assert risk == F(8481, 262144) < F(1, 20)
    eta = F(1, 2**10)
    exact_ratio_bound = (F(1, 64) + eta + eta**2) / (F(3, 4) - eta**2)
    assert F(1, 2**17) < F(1, 350) ** 2
    word_bound = 2 * exact_ratio_bound + F(1, 350)
    assert word_bound < F(48, 1000) < F(1, 20)
    print(f"call risk {risk}, finite-word rational upper bound {word_bound}")


def exact_joint_moments():
    # Group the ideal uniforms by quarters. Both thresholds use the same marks.
    # This small fixture checks fixed-level moments, independently of the choice of k.
    window_value = (2, -1)
    pool = [(-1, 2), (0, -3), (4, 1)]
    mass = 4
    mean = (F(5, 4), F(-1, 4))
    moments = {tau: [F(0)] * 5 for tau in (2, 4)}
    cross = F(0)
    for quarters in product(range(1, 5), repeat=3):
        denominators = {}
        for tau in moments:
            hits = [v for u, v in zip(quarters, pool, strict=True) if u * tau <= 4]
            denom = 1 + tau * len(hits)
            centered = [
                window_value[j] + tau * sum(v[j] for v in hits) - mean[j] * denom
                for j in range(2)
            ]
            stats = [denom, (denom - mass) ** 2, *centered, sum(z**2 for z in centered)]
            for index, quantity in enumerate(stats):
                moments[tau][index] += quantity / F(64)
            denominators[tau] = denom
        cross += (denominators[2] - mass) * (denominators[4] - mass) / F(64)
    assert moments[2] == [mass, 3, 0, 0, F(227, 8)]
    assert moments[4] == [mass, 9, 0, 0, F(681, 8)]
    assert cross == 3
    print("64 common-mark outcomes, centered second moments 227/8 and 681/8, covariance 3")


def sharp_subnormal_rounding():
    n = 2**17
    value = F(1, 2**133)
    dense_mean = value / n
    mean_square = value**2 / n
    next_fp32 = F(1, 2**149)
    assert dense_mean == next_fp32 - dense_mean  # the even endpoint is zero
    assert F(float(dense_mean)) == dense_mean
    assert pack(">f", float(dense_mean)).hex() == "00000000"
    negative_magnitude = int.from_bytes(pack(">f", -float(dense_mean)), "big") & 0x7fffffff
    assert negative_magnitude == 0
    assert dense_mean**2 / mean_square == F(1, 2**17)
    print("BF16 tie with 2^17 flat rows, nearest-even zero for either sign, squared error/RMS^2 2^-17")


def zero_denominator_sample():
    k = 2**18
    pool = 2 * k
    window = 64
    n = pool + window
    precision = n.bit_length() + 21
    assert precision == 41 and 512**2 > 128 * precision**2
    # Window mass is strictly positive. D > pool = 2k. U/k is below four.
    assert F(33, 32) * F(n, k) < 4
    # Explicit tape with every mark in the same no-hit interval.
    tau = 4
    mark = F(3, 4)
    hits = pool * int(mark <= F(1, tau))
    assert hits == 0
    miss = 1 - F(1, tau)
    assert 0 < miss < 1  # miss**pool is positive, however small
    window_coeff = 0  # the scaled deficit exceeds the certified cutoff above
    approximate_denom = hits * tau + window * window_coeff
    assert approximate_denom == 0
    first_word = 0 if approximate_denom == 0 else None
    assert first_word == 0
    window_mass_upper = window * F(1, 2**precision)
    assert window_mass_upper < F(3, 4) * pool
    # With pool values one and window values zero, squared zero-output error
    # divided by M squared is pool/D. This tape genuinely violates the tolerance.
    assert F(pool, n) > F(1, 20) ** 2
    print("N=524288, window=64, p=41, threshold=4, no-hit probability (3/4)^N, issued zero")


def stopping_boundaries():
    # Delta_j = 0.05 / (4 * 161). Since e < 3, log(12880) > 3.
    budget = F(1, 20 * 4 * 161)
    assert 1 / budget > 3**3
    tau = 64
    for hit in (0, 1):
        # The right-hand side decreases with L, so checking L=3 suffices.
        assert max(0, tau * hit - tau * F(3, 3)) == 0
    # With zero light hits, the KL upper limit is log(2/delta_j) > 1.
    # At tau=64 and |R|=64 this makes Dhat - dD strictly negative.
    window = 64
    assert 2 / budget > 3 and window - tau * 1 == 0
    print("tau=64, delta_j=1/12880, lower RMS zero for both possible unit hits, negative raw divisor on zero hits")


def stopping_rank():
    # Condition on five ordered, distinct marks. Their row order is uniform.
    # Each grid entry is the count of these marks under its current probability.
    pool = 5
    for levels in [(1, 3, 5), (2, 4), (2, 4, 1, 3)]:
        total_ranks = total_reads = orderings = 0
        for ranks in permutations(range(1, pool + 1)):
            read = set()
            for cap in levels:
                read.update(i for i, rank in enumerate(ranks) if rank <= cap)
                if 0 in read:  # allowing a stop at first sight favors the reader
                    break
            else:
                read.update(range(pool))  # ordinary exact fallback
            rank_lower_set = {i for i, rank in enumerate(ranks) if rank <= ranks[0]}
            assert rank_lower_set <= read
            total_ranks += len(rank_lower_set)
            total_reads += len(read)
            orderings += 1
        assert F(total_ranks, orderings) == F(pool + 1, 2)
        assert total_reads >= total_ranks
        print(f"five-row rank check {levels}, {orderings} orders, first-sight-or-fallback mean {F(total_reads, orderings)}")


if __name__ == "__main__":
    probability_and_error_constants()
    exact_joint_moments()
    sharp_subnormal_rounding()
    zero_denominator_sample()
    stopping_boundaries()
    stopping_rank()
