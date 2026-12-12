"""Independent exact checks for the compact rational-value attention packet."""

from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, isqrt
from pathlib import Path
import json
import runpy


SUBJECT = Path(__file__).resolve().parents[2] / "rational-values" / "compact-format"
CODEC = runpy.run_path(str(SUBJECT / "codec.py"))
AUTHOR = json.loads((SUBJECT / "receipt.json").read_text())
K = 1024
D = 128


def pow2(exponent):
    return F(2) ** exponent


def last(b):
    return K * (2 * b + 11)


def field_bits(b):
    return 11 + (2 * b + 10).bit_length()


def signed_code(rank, sign):
    return 0 if rank == 0 else 2 * rank - int(sign > 0)


def units(rank):
    # Magnitude in integer units of the smallest subnormal. Includes the cap.
    bin_index, offset = divmod(rank, K)
    return offset if bin_index == 0 else (K + offset) << (bin_index - 1)


def nearest(b, value):
    """Binary search in increasing integer positions, followed by exact distances."""
    step = pow2(-b - 20)
    target = abs(value) / step
    limit = last(b)
    pos = bisect_left(range(limit + 1), target, key=units)
    choices = range(max(0, pos - 1), min(pos, limit) + 1)
    rank = min(choices, key=lambda r: (abs(units(r) - target), r % 2))
    sign = -1 if value < 0 else 1
    return signed_code(rank, sign), sign * units(rank) * step


def leb(b):
    return bytes(((b >> i) & 127) | (128 if i + 7 < b.bit_length() else 0)
                 for i in range(0, b.bit_length(), 7))


def wire(b, codes):
    assert len(codes) == D
    width = field_bits(b)
    bits = "".join(format(code, f"0{width}b") for code in codes)
    assert len(bits) == D * width
    return leb(b) + bytes(int(bits[i:i + 8], 2) for i in range(0, len(bits), 8))


def rejects(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise AssertionError(f"{function.__name__} accepted invalid input")


def exhaustive():
    # Generate consecutive integer grid points by the spacing alone, without
    # enumerating exponents or calling either rank formula.
    b = 2
    cap = 1 << (2 * b + 20)
    ordered = [0]
    while ordered[-1] < cap:
        x = ordered[-1]
        ordered.append(x + (1 << max(0, x.bit_length() - 11)))
    assert ordered[-1] == cap and len(ordered) == last(b) + 1
    assert all(units(rank) == x for rank, x in enumerate(ordered))
    step = pow2(-b - 20)
    values = [F(0)]
    for x in ordered[1:]:
        values.extend((x * step, -x * step))
    for code, value in enumerate(values):
        assert CODEC["decode_coordinate"](b, code) == value
        assert CODEC["encode_coordinate"](b, value) == code
    for code in range(len(values), 1 << field_bits(b)):
        rejects(CODEC["decode_coordinate"], b, code)

    interior = 0
    for rank, (left, right) in enumerate(zip(ordered, ordered[1:])):
        for weight, winner in ((F(1, 3), rank), (F(1, 2), rank + rank % 2),
                               (F(2, 3), rank + 1)):
            point = step * (left + weight * (right - left))
            for sign in (1, -1):
                assert CODEC["encode_coordinate"](b, sign * point) == signed_code(winner, sign)
                interior += 1
    return {"b": b, "all_valid_words": len(values),
            "all_reserved_words": (1 << field_bits(b)) - len(values),
            "signed_interior_comparisons": interior}


def frames():
    # Each field-width transition occurs when 2b+11 passes a power of two.
    for k in range(4, 80):
        before = ((1 << k) - 12) // 2
        assert CODEC["field_width"](before) == 11 + k
        assert CODEC["field_width"](before + 1) == 12 + k
    checked = []
    rejections = 0
    for b in (1, 2, 3, 11, 27, 59, 123, 127, 128, 201, 251, 507, 1019, 16383, 16384):
        step = pow2(-b - 20)
        cap = pow2(b)
        pattern = [0, step / 2, -3 * step / 2, 1023 * step, -1024 * step,
                   F(4095, 2) * step, -2049 * step, F(1, 3), F(-1, 7),
                   cap - pow2(b - 12), -cap + pow2(b - 12), 3 * cap, -4 * cap]
        coordinates = (pattern * D)[:D]
        results = [nearest(b, value) for value in coordinates]
        codes, expected = zip(*results)
        frame = wire(b, codes)
        assert CODEC["encode_head"](b, coordinates) == frame
        assert CODEC["decode_head"](frame) == (b, list(expected))
        assert len(frame) == len(leb(b)) + 16 * field_bits(b)

        damaged = [b"", b"\x80", bytes(5 * [0xFF]), b"\x00" + frame, frame[:-1],
                   frame + b"\x00", leb(b)[:-1] + bytes((leb(b)[-1] | 128, 0)) + frame[len(leb(b)):]]
        for position in (0, 1, 17, 63, 127):
            for unused in (2 * last(b) + 1, (1 << field_bits(b)) - 1):
                altered = list(codes)
                altered[position] = unused
                damaged.append(wire(b, altered))
        for bad in damaged:
            rejects(CODEC["decode_head"], bad)
        rejections += len(damaged)
        checked.append((b, field_bits(b), len(leb(b)), len(frame)))
    assert {w % 8 for _, w, _, _ in checked} == set(range(8))

    # The value of this width is enormous. These particular payloads decode
    # to small rationals, allowing the full header and payload to be exercised.
    huge = (1 << 2048) + (1 << 1024) + 51
    one_rank = K * (huge + 11)
    values = [0, 1, -1, F(3, 2)] * 32
    ranks = [0, one_rank, one_rank, one_rank + K // 2] * 32
    frame = wire(huge, [signed_code(r, v) for r, v in zip(ranks, values)])
    assert CODEC["encode_head"](huge, values) == frame
    assert CODEC["decode_head"](frame) == (huge, values)
    return {"checked_b_field_bits_header_bytes_frame_bytes": checked,
            "consecutive_field_width_transitions": 76,
            "malformed_frames_rejected": rejections,
            "huge_width": {"bit_length_of_b": huge.bit_length(), "header_bytes": len(leb(huge)),
                           "field_bits": field_bits(huge), "frame_bytes": len(frame)}}


def weight(gap):
    """Rational bounds for the physical weights used by the two fixtures."""
    scale = 1 << 80
    root = isqrt(128 * scale**2)
    lo, hi = gap * scale / (root + 1), gap * scale / root
    if lo >= 1:
        assert lo >= 80
        return F(0), pow2(-int(lo))  # e > 2
    assert hi < 1

    def taylor(x, degree):
        total = term = F(1)
        for i in range(1, degree + 1):
            term *= -x / i
            total += term
        return total

    return taylor(hi, 11), taylor(lo, 12)


def representative(b, value):
    if not value:
        return F(0)
    exponents = range(-b, b + 1)
    pos = bisect_right(exponents, abs(value), key=pow2) - 1
    unit = pow2(exponents[pos] - 10)
    return (1 if value > 0 else -1) * (abs(value) // unit) * unit


def upper_ppm(squared):
    n = squared * 10**12
    lower = isqrt(n.numerator // n.denominator)
    return lower + (lower * lower < n)


def issued(rows, b):
    """Use the shared cut coefficients with exact counts on each admitted row."""
    n = sum(m for m, _, _ in rows)
    p = n.bit_length() + 32
    channels = len(rows[0][2])
    numerator = [F(0)] * channels
    bounds = [[F(0), F(0)] for _ in numerator]
    den = denlo = denhi = energylo = F(0)
    for m, gap, values in rows:
        lo, hi = weight(gap)
        denlo += m * lo
        denhi += m * hi
        energylo += m * lo * sum(v * v for v in values)
        cut = max(1, ceil(32 * gap))
        c = 0
        if cut <= 512 * p:
            w0, w1 = weight(F(cut, 32))
            c = int((1 << p) * w0)
            assert c == int((1 << p) * w1)
        den += m * c
        for j, v in enumerate(values):
            numerator[j] += m * c * representative(b, v)
            t0, t1 = sorted((m * lo * v, m * hi * v))
            bounds[j][0] += t0
            bounds[j][1] += t1
    y = [num / den for num in numerator] + [F(0)] * (D - channels)
    codes, decoded = zip(*(nearest(b, value) for value in y))
    frame = wire(b, codes)
    assert CODEC["encode_head"](b, y) == frame
    assert CODEC["decode_head"](frame) == (b, list(decoded))

    def relative_sq(vector):
        error = F(0)
        for coord, numerators in zip(vector, bounds):
            error += max(abs(coord - val / d) for d in (denlo, denhi) for val in numerators)**2
        return error * denhi / energylo

    ysq, xsq = relative_sq(y), relative_sq(decoded)
    assert ysq < F(9, 1000)**2 and xsq < F(19, 1000)**2
    return y, decoded, {"rows": n, "active_codes": codes[:channels], "frame_sha256": sha256(frame).hexdigest(),
                        "pre_round_upper_ppm": upper_ppm(ysq), "compact_upper_ppm": upper_ppm(xsq)}


def nonflat():
    b = 201
    v = pow2(1 - b)
    mixed = (F(2, 7), F((1 << 170) - 1, 1031), v)
    rows = [(41, F(0), mixed), (40, F(1, 32) - pow2(-40), tuple(-u for u in mixed)),
            (11, F(1, 32) + pow2(-40), (F(-5, 13), F((1 << 144) + 1, 1027), F(3, 257))),
            (2, F(1000), (F(0), F(-97, 31), F(1, 2)))]
    _, _, replay = issued(rows, b)
    frozen = AUTHOR["physical_issuer_fixtures"]["nonflat_signed"]
    assert replay["frame_sha256"] == frozen["packet_sha256"]
    assert list(replay["active_codes"]) == frozen["output_codes_on_active_channels"]
    assert replay["pre_round_upper_ppm"] == frozen["unrounded_error_upper_ppm"]
    assert replay["compact_upper_ppm"] == frozen["compact_error_upper_ppm"]

    step = pow2(-b - 20)
    witness = [(3, F(0), (v, -v)), (3067, F(1, 64), (F(0), F(0)))]
    y, decoded, guard = issued(witness, b)
    assert y[0] / step == F(3 * (1 << 21), 3070) == -y[1] / step
    fixed_word = round(y[0] / step)
    assert fixed_word == 2049 and decoded[0] == -decoded[1] == 2050 * step
    assert nearest(b, fixed_word * step)[1] == 2048 * step
    guard.update({"absolute_ratio_in_step_units": str(y[0] / step), "fixed_word": fixed_word,
                  "direct_compact_in_step_units": 2050, "after_fixed_word_in_step_units": 2048})
    return {"frozen_nonflat": replay, "double_round_witness": guard}


def mass_and_width():
    b = 201
    a, step = pow2(-b), pow2(-b - 20)
    one_row_tiny = pow2(1 - b)
    tiny_code = CODEC["encode_coordinate"](b, one_row_tiny)
    assert CODEC["decode_coordinate"](b, tiny_code) == one_row_tiny
    v = F(1, (1 << b) - 1)
    assert representative(b, v) == a
    for sign in (1, -1):
        n = 1 << 21
        o, y = sign * v / n, sign * a / n
        assert abs(y) == step / 2 and abs(o) > step / 2
        xtrue = nearest(b, o)[1]
        assert xtrue == sign * step and nearest(b, y)[1] == 0
        assert (xtrue - o)**2 / (v * v / n) == pow2(-21) * (1 - pow2(1 - b))**2
        assert CODEC["encode_coordinate"](b, y) == 0
        n = 1 << 2000
        o, y = sign * v / n, sign * a / n
        assert nearest(b, y)[1] == 0 and CODEC["encode_coordinate"](b, y) == 0
        assert o**2 / (v * v / n) == pow2(-2000)

    raw = [(0, (1 << 513) - 1), (-3, 24)]
    raw_b = max(max(abs(num).bit_length(), den.bit_length()) for num, den in raw)
    reduced = [F(num, den) for num, den in raw]
    reduced_b = max(max(abs(x.numerator).bit_length(), x.denominator.bit_length()) for x in reduced)
    assert (raw_b, reduced_b) == (513, 4)
    one_row = reduced + [F(0)] * (D - len(reduced))
    for width in (raw_b, reduced_b):
        assert CODEC["decode_head"](CODEC["encode_head"](width, one_row)) == (width, one_row)
    zero = [F(0)] * D
    assert CODEC["encode_head"](raw_b, zero) == wire(raw_b, [0] * D)
    assert CODEC["decode_head"](wire(raw_b, [0] * D)) == (raw_b, zero)
    return {"raw_width_with_unreduced_zero": raw_b, "reduced_width": reduced_b,
            "near_first_midpoint_mass": "2^-21", "near_midpoint_truth_rank": 1,
            "near_midpoint_issuer_rank": 0, "tiny_positive_RMS_squared_relative_error": "2^-2000"}


def signed_counts():
    # Each length-8 or length-16 stratum contributes its central row or its
    # immediate successor. The choices disagree at the top-score prefix end.
    def sample_hits(size, prefix):
        stride = size // 1024
        mid = range(stride // 2, size, stride)
        return sum(r + 1 <= prefix for r in mid), sum(r <= prefix for r in mid)

    low, high = sample_hits(8192, 4116)
    all_low, all_high = sample_hits(16384, 8232)
    assert (low, high) == (all_low, all_high) == (514, 515)
    b = 137
    actual = (1 << b) - 1
    y = representative(b, F(actual)) * high / low
    assert y > 1 << b
    alternating = [y, -y] * 64
    codes = [2 * last(b) - 1, 2 * last(b)] * 64
    frame = wire(b, codes)
    assert CODEC["encode_head"](b, alternating) == frame
    assert CODEC["decode_head"](frame) == (b, [1 << b, -(1 << b)] * 64)
    assert sha256(frame).hexdigest() == AUTHOR["symmetric_endpoints_from_fixed_sample"]["packet_sha256"]

    # Top and tail populations are paired at both value signs. The true mean
    # is zero; assigning opposite legal tie choices to signs gives positive y.
    y = F(8192 * high - 8192 * low, 16384 * all_low)
    assert y == F(1, 1028)
    code, x = nearest(1, y)
    assert 0 < x < F(19, 1000)
    assert CODEC["encode_head"](1, [y] * D) == wire(1, [code] * D)
    assert CODEC["decode_head"](wire(1, [code] * D)) == (1, [x] * D)
    return {"sample_hits": [low, high], "two_clamp_endpoint_counts": [64, 64],
            "clamp_relative_error": str(F(1, actual)), "cancellation_pre_round_per_coordinate": str(y),
            "cancellation_issued_relative_error": str(x), "cancellation_positive_coordinates": D}


def packing():
    result = []
    tol = F(19, 1000)
    for b in (1, 2, 3, 7, 63, 201, 512, 1025):
        c = pow2(1 - b)
        upper = F(0)
        message_count = 0
        for j in range(1 - b, b):
            t = pow2(j)
            assert max(t.numerator.bit_length(), t.denominator.bit_length(),
                       c.numerator.bit_length(), c.denominator.bit_length()) == b
            assert t * t + c * c <= 2 * t * t
            # 3/2 exceeds sqrt(2), making this a rational enclosure of the
            # whole acceptable first-coordinate interval, with outward slack.
            assert upper < (1 - 3 * tol / 2) * t
            upper = (1 + 3 * tol / 2) * t
            message_count += 1
        assert message_count == 2 * b - 1
        result.append({"b": b, "messages": message_count, "fixed_bits": (message_count - 1).bit_length(),
                       "variable_worst_case_bits": message_count.bit_length() - 1})
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    assert F(1, 1 << 21) < F(691, 10**6)**2 < F(1, 1000)**2
    print(json.dumps({"exhaustive_b2": exhaustive(), "framing": frames(), "attention": nonflat(),
                      "tiny_mass_and_width": mass_and_width(), "signed_counts": signed_counts(),
                      "packing": packing()},
                     indent=2, sort_keys=True))
