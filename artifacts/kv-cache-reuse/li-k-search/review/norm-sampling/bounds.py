"""Independent exact checks for the fixed-format sampler, its guards and constants."""
from bisect import bisect_left
from fractions import Fraction as F
from math import factorial, isqrt, lcm
import json

A = F(1, 2**133)
C2 = 128 << 532
K = F(129, 128)
KAPPA = F(63, 62)
ETA = F(1, 2**24)
DELTA = F(1, 2**14)
ZERO = 65535
WEIGHTS = tuple(m << t for t in range(266) for m in range(128, 256))
SQUARES = tuple(w*w for w in WEIGHTS)
NATIVE_MAX = 255 << 253  # BF16 maximum in units of 2^-133.
ENERGY_MAX = 128*NATIVE_MAX**2
COMMON = (1 << 258)*lcm(*range(128, 256))


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def norm_code(energy):
    if energy == 0:
        return ZERO, 0
    code = bisect_left(SQUARES, energy << 14)
    s = WEIGHTS[code]
    assert (code == 0 or SQUARES[code-1] < energy << 14) and energy << 14 <= s*s
    assert s*s <= 129**2 * energy and 0 < s <= 1 << 272
    return code, s


def sqrt_upper(x, bits=90):
    precision = 1 << bits
    root = isqrt(floor(x * precision**2))
    return F(root + int(root*root < x*precision**2), precision)


def atanh_log(z, terms=45):
    """Enclose log((1+z)/(1-z)) by summing its power series and bounding the tail."""
    power = F(z)
    lo = 0
    for i in range(terms):
        lo += 2*power / (2*i+1)
        power *= z*z
    return lo, lo + 2*power / ((2*terms+1)*(1-z*z))


def bernstein_checks():
    # A rational lower Taylor sum certifies each upper failure bound.
    risk = {}
    for draws, t, variance, radius, threshold in (
        (4608, F(6, 125), K, K+1, F(48553, 10**6)),
        (8192, F(19, 500), K, K+1, F(26125, 10**6)),
        (9216, F(1, 25), F(1), F(331, 10), F(49, 1000)),
    ):
        z = draws*t**2 / (2*(variance+radius*t/3))
        lower_exp = sum(z**j / factorial(j) for j in range(65))
        upper = 8/lower_exp
        assert upper < threshold
        risk[draws] = ceil(10**12*upper)/10**12

    l2, u2 = atanh_log(F(1, 3))
    l54, u54 = atanh_log(F(1, 9))
    assert F(50751738, 10**7) < 7*l2+l54 < 7*u2+u54 < F(5075174, 10**6)
    factor = sqrt_upper(KAPPA / (1-ETA))
    bias = (F(1, 4096)+(KAPPA-1)/2)*sqrt_upper(1/(1-ETA))
    u = F(1, 2**24)
    sub = sqrt_upper(F(128)) / 2**17
    errors = {
        "exact_tilt": F(6, 125)+DELTA*K+u*(1+DELTA)*K+21*sub*sqrt_upper(K*(1+DELTA)),
        "exact_tilt_small_normalizer": sqrt_upper(K/(441*(1-DELTA))),
        "exact_tilt_large_gap": sqrt_upper(K/4096),
        "direct_tilt": bias+factor*(F(19, 500)+u*K+32*sub*sqrt_upper(K)),
        "direct_small_normalizer": bias+factor*sqrt_upper(K/1024),
        "clipped_ordinary": F(1, 25)+K/128+F(26, 25)*u+21*F(1001, 1000)*sub,
        "extrema_ordinary": F(499, 10000)+(1+F(499, 10000))*u+sub,
        "extrema_dyadic": F(49999, 10**6)+(1+F(49999, 10**6))*u,
    }
    limits = [49882, 47810, 50000, 49410, 39933, 49700, 50000, 50000]
    for e, limit in zip(errors.values(), limits, strict=True):
        assert e < F(limit, 10**6)
    assert F(65, 64)/(1-F(1, 4096)) < KAPPA
    assert (1-F(1, 2**20))**2*(1-F(1, 2**16)) >= 1-F(1, 2**15)
    d = F(1, 2**15)
    assert 1-(1-d)**2 <= DELTA and 1/(1-d)-1 <= DELTA
    return {"group_failure_upper": risk,
            "normalized_error_upper": {k: ceil(v*10**12)/10**12 for k, v in errors.items()}}


def encoding_checks():
    checked = set()
    for w in WEIGHTS:
        if w*w > 129**2 * ENERGY_MAX:
            break
        pivot = (w*w) >> 14
        checked.update(x for x in (pivot-1, pivot, pivot+1) if 0 <= x <= ENERGY_MAX)
    checked.update((ENERGY_MAX, 0, 1, 2))
    for energy in checked:
        code, s = norm_code(energy)
        if s:
            assert (COMMON*F(128, s)).denominator == 1
        else:
            assert code == ZERO and energy == 0
    for exponent in range(255):
        for mantissa in range(128):
            magnitude = mantissa if exponent == 0 else (128+mantissa) << (exponent-1)
            assert norm_code(magnitude*magnitude)[1] == magnitude << 7
    return {"boundary_energies": len(checked), "single_coordinate_words_both_signs": 65280,
            "maximal_native_norm_code": norm_code(ENERGY_MAX)[0], "common_denominator_bits": COMMON.bit_length()}


ROOT_C = isqrt(C2 << 160)


def gap_interval(deficit):
    return F(deficit << 80, ROOT_C+1), F(deficit << 80, ROOT_C)


def exp_interval(z, bits):
    """Exact outward dyadic bounds on exp(-z), using an alternating series and repeated squaring."""
    assert z >= 0
    if z >= bits:
        return F(0), F(1, 2**bits)
    splits = max(0, ceil(2*z).bit_length())
    grid = 1 << (bits+splits+6)
    y = z / (1 << splits)
    if not y:
        return F(1), F(1)
    term = total = F(1)
    j = 1
    while True:
        term *= -y/j
        other = total + term
        if abs(term)*grid <= 1:
            break
        total = other
        j += 1
    lo, hi = floor(min(total, other)*grid), ceil(max(total, other)*grid)
    for _ in range(splits):
        lo = lo*lo//grid
        hi = (hi*hi + grid-1)//grid
    return F(lo, grid), F(hi, grid)


def exp_gap(deficit, bits):
    lo, hi = gap_interval(deficit)
    return exp_interval(hi, bits)[0], exp_interval(lo, bits)[1]


def fine_lower(dots, scalars):
    active = [(x, v) for x, v in zip(dots, scalars) if v]
    m = max(x for x, v in active)
    mi, ma = min(v for x, v in active), max(v for x, v in active)
    span = 0
    while mi*(1 << span) < ma:
        span += 1
    H = len(dots).bit_length()+span+20
    bins = {}
    lower = upper = F(0)
    for x, scalar in active:
        # z <= j/65536 is a nonnegative integer-square comparison.
        deficit = m-x
        u = (deficit << 16)**2
        j = isqrt(u//C2)
        j += j*j*C2 < u
        if j <= H*65536:
            edge = max(1, j)
            bins[edge] = bins.get(edge, 0) + scalar
        el, eu = exp_gap(deficit, 820)
        lower += scalar*el
        upper += scalar*eu
    coefficient_bits = 2*H+22
    grid = 1 << coefficient_bits
    approx = sum(total*floor(exp_interval(F(j, 65536), coefficient_bits+4)[0]*grid)
                 for j, total in bins.items()) / F(grid)
    assert (1-F(1, 2**15))*upper <= approx <= lower
    return m, approx, lower, upper, H*65536


def rounding(x):
    """Return the exact clipped binary32 word by rounding a significand in integer units."""
    magnitude = min(abs(x), NATIVE_MAX*A)
    if magnitude == 0:
        return 0
    exponent = magnitude.numerator.bit_length() - magnitude.denominator.bit_length()
    exponent -= magnitude < F(2)**exponent
    step = F(2)**max(-149, exponent-23)
    lower, remainder = divmod(magnitude, step)
    mantissa = lower + (remainder*2 > step or (remainder*2 == step and lower % 2 == 1))
    represented = mantissa * step
    if represented < F(2)**-126:
        bits = int(represented * 2**149)
    else:
        e = represented.numerator.bit_length() - represented.denominator.bit_length()
        e -= represented < F(2)**e
        bits = ((e+127) << 23) + int(represented/F(2)**(e-23)) - (1 << 23)
    return bits | ((x < 0) << 31)


def witnesses():
    small_s = norm_code(2)[1]
    tilted_sub = A*F(small_s+128, 2*small_s)
    assert (tilted_sub*2**149).denominator != 1 and rounding(tilted_sub) == 55814
    s1, s2 = (norm_code(e)[1] for e in (NATIVE_MAX**2, ENERGY_MAX))
    raw_mag = F(s1+s2, 2**141)
    assert raw_mag > 2**128 and rounding(raw_mag) == 0x7f7f0000
    assert rounding(-raw_mag) == 0xff7f0000 and rounding(F(1, 2**150)) == 0
    assert rounding(F(3, 2**150)) == 2 and rounding(-F(3, 2**150)) == 0x80000002
    # A zero maximizer, a tie at the positive maximum, and a huge norm below both grids.
    dots = [0] + [-isqrt(C2 * d*d)//16 for d in (15, 15, 42, 32000)]
    scalar = [0, 3, 2, 5, NATIVE_MAX]  # Norms in multiples of a, each a single-coordinate BF16 value.
    m, dlow, dl, du, d_cuts = fine_lower(dots, [1]*5)
    mpos, zlow, zl, zu, s_cuts = fine_lower(dots, scalar)
    gap_lo, gap_hi = exp_gap(m-mpos, 900)
    rhat_a = gap_lo * zlow / dlow
    rlo_a, rhi_a = gap_lo*zl/du, gap_hi*zu/dl
    assert (1-DELTA)*rhi_a <= rhat_a <= (1+DELTA)*rlo_a
    # A single very late positive value can be excluded by every direct cell or trigger the true-tilt gap guard.
    huge_deficit = 1 << 1000
    assert huge_deficit**2 >= C2*(2+540)**2
    assert sqrt_upper(K/4096) < F(1, 20) and F(1, 32) < F(1, 20)
    # With flat scores, [e1,-3e1,0] has rational proposal and accepted masses.
    ordinary_mean = F(-2, 3)
    ordinary_var = F(10, 3) - ordinary_mean**2
    tilt_var = F(4, 3)**2 - ordinary_mean**2
    assert ordinary_var == F(26, 9) and tilt_var == F(4, 3)
    return {"off_grid_direct_coordinate_in_a": str(tilted_sub/A), "subnormal_word": hex(rounding(tilted_sub)),
            "unclipped_witness_exceeds_2_to_128": True, "clipped_word": hex(rounding(raw_mag)),
            "scalar_fixture_cut_count": d_cuts+s_cuts,
            "scalar_relative_error_upper": float(max(abs(rhat_a/rlo_a-1), abs(rhat_a/rhi_a-1))),
            "separated_positive_maximum_gap_over_C": float(gap_interval(m-mpos)[0]),
            "huge_deficit_bit_length": huge_deficit.bit_length()}


if __name__ == "__main__":
    print(json.dumps({"constants": bernstein_checks(), "encoding": encoding_checks(),
                      "witnesses": witnesses()}, indent=2, sort_keys=True))
