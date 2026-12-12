"""Independent integer check of the integration review's opposite-query witness."""

from fractions import Fraction
import json


def check():
    n = 65536
    levels = n.bit_length()  # ceil(log2(n + 1)) at this positive integer n
    magnitude = 32 * (levels + 40)
    scale = 1 << 48
    lower = 0
    for i in range(1, n + 1):
        # sqrt(128) > 11, exp(-x) >= max(0, 1-x). Round each
        # nonnegative lower bound downward before adding; no floats enter.
        denominator = 11 * n * i
        numerator = denominator - magnitude * (n - i)
        lower += max(0, numerator * scale // denominator)
    sparse = 1 + Fraction(n - 1, 1 << (levels + 13))
    reported = Fraction(39 * lower, 40 * scale)
    assert sparse < Fraction(1000062, 1000000)
    assert reported / n > Fraction(9602, 10000)
    return {
        "n": n,
        "query_magnitude": magnitude,
        "keys": "e1 / i",
        "positive_entire_grid_union_strict_upper": str(sparse),
        "negative_first_level_expected_hits_lower": str(Fraction(lower, scale)),
        "negative_reported_fraction_lower_eta_1_over_40": str(reported / n),
        "negative_reported_fraction_lower_decimal": float(reported / n),
        "derivation": "sqrt(128)>11; exp(-x)>=max(0,1-x); every summand rounded downward to 2^-48; one-unit HT true hits at first threshold",
    }


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
