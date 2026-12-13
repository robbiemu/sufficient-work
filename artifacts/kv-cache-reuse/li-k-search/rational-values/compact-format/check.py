"""Exact format checks and physical attention fixtures for compact output fields."""

from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import runpy

from codec import (
    DIMENSION, decode_coordinate, decode_head, dyadic, encode_coordinate, encode_head,
    field_width, rank_limit, width_header,
)


# Reuse the frozen issuer's physical weight enclosures and representative labels.
PRIOR = runpy.run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
TOLERANCE = F(19, 1000)


def raw_width(value):
    return max(1, value.numerator.bit_length(), value.denominator.bit_length())


def code_for(rank, negative):
    return 0 if rank == 0 else 2 * rank - (not negative)


def exhaustive_grid(b):
    # This direct list is a test oracle. The encoder does not build it.
    positive = [j * dyadic(-b - 20) for j in range(1024)]
    positive.extend((1024 + j) * dyadic(e - 10)
                    for e in range(-b - 10, b) for j in range(1024))
    positive.append(dyadic(b))
    last = len(positive) - 1
    assert last == rank_limit(b) == 1024 * (2 * b + 11)
    assert 1 << (field_width(b) - 1) < 2 * last + 1 <= 1 << field_width(b)
    comparisons = 0
    for i, point in enumerate(positive):
        for negative in (False, True):
            sign = -1 if negative else 1
            code = code_for(i, negative)
            assert encode_coordinate(b, sign * point) == code
            assert decode_coordinate(b, code) == sign * point
            comparisons += 2
            if i == last:
                continue
            gap = positive[i + 1] - point
            assert gap > 0
            for numerator, expected in ((1, i), (2, i + i % 2), (3, i + 1)):
                x = point + numerator * gap / 4
                assert encode_coordinate(b, sign * x) == code_for(expected, negative)
                comparisons += 1
    return {"b": b, "signed_levels": 1 + 2 * last, "bits": field_width(b),
            "decode_encode_and_midpoint_checks": comparisons}


def frame_case(b):
    lo = dyadic(-b - 20)
    hi = dyadic(b)
    pattern = [0, lo / 2, -3 * lo / 2, 1023 * lo, 1024 * lo,
               -1025 * lo, hi, -hi, 2 * hi, -3 * hi, F(1, 3), F(-1, 7)]
    coordinates = [pattern[i % len(pattern)] for i in range(DIMENSION)]
    wire = encode_head(b, coordinates)
    recovered_b, recovered = decode_head(wire)
    assert recovered_b == b
    assert recovered == [decode_coordinate(b, encode_coordinate(b, x)) for x in coordinates]
    assert encode_head(b, recovered) == wire
    assert len(wire) == len(width_header(b)) + 16 * field_width(b)
    assert field_width(b) == 11 + (2 * b + 10).bit_length()
    unused = (2 * rank_limit(b) + 1) << (127 * field_width(b))
    damaged = width_header(b) + unused.to_bytes(16 * field_width(b), "big")
    for invalid in (b"", b"\x80", b"\x00", b"\x81\x00" + wire, wire[:-1], wire + b"\x00", damaged):
        try:
            decode_head(invalid)
        except ValueError:
            continue
        raise AssertionError("invalid frame accepted")
    return {"b": b, "field_bits": field_width(b), "header_bytes": len(width_header(b)),
            "head_bytes": len(wire), "fixed_point_head_bytes": len(width_header(b)) + 16 * (2 * b + 22),
            "packet_sha256": sha256(wire).hexdigest()}


def ceiling_root(value):
    root = isqrt(value.numerator // value.denominator)
    return root if root * root == value else root + 1


def physical_fixture(rows):
    """Issue on a compressed physical prefix with exact counts for the cuts."""
    b = max(raw_width(v) for _, _, values in rows for v in values)
    channels = len(rows[0][2])
    assert all(len(values) == channels for _, _, values in rows)
    assert min(gap for _, gap, _ in rows) == 0
    n = sum(count for count, _, _ in rows)
    precision = n.bit_length() + 32
    common = 1 << precision
    den_lo = den_hi = energy_lo = approximate_den = F(0)
    lower = [F(0)] * channels
    upper = lower.copy()
    approximate_num = lower.copy()
    for count, gap, values in rows:
        wlo, whi = PRIOR["physical"](gap)
        den_lo += count * wlo
        den_hi += count * whi
        energy_lo += count * wlo * sum(v * v for v in values)
        first = max(1, PRIOR["ceil_fraction"](32 * gap))
        step_weight = F(0)
        if first <= 512 * precision:
            slo, shi = PRIOR["physical"](F(first, 32))
            assert int(common * slo) == int(common * shi)
            step_weight = F(int(common * slo), common)
        approximate_den += count * step_weight
        for j, v in enumerate(values):
            tag = PRIOR["label"](v.numerator, v.denominator)
            approximate_num[j] += count * step_weight * PRIOR["representative"](tag)
            low, high = sorted((count * wlo * v, count * whi * v))
            lower[j] += low
            upper[j] += high
    assert approximate_den > 0
    y = [v / approximate_den for v in approximate_num] + [F(0)] * (DIMENSION - channels)
    packet = encode_head(b, y)
    decoded_b, x = decode_head(packet)
    assert decoded_b == b

    def upper_error_sq(values):
        error = F(0)
        for j in range(channels):
            corners = [v / den for v in (lower[j], upper[j]) for den in (den_lo, den_hi)]
            error += max(abs(values[j] - min(corners)), abs(values[j] - max(corners))) ** 2
        assert all(v == 0 for v in values[channels:])
        if energy_lo == 0:
            assert error == 0
            return F(0)
        return error * den_hi / energy_lo

    raw_error = upper_error_sq(y)
    compact_error = upper_error_sq(x)
    assert raw_error < F(9, 1000) ** 2 and compact_error < TOLERANCE**2
    return {"rows": n, "value_width": b, "field_bits": field_width(b), "packet_bytes": len(packet),
            "output_codes_on_active_channels": [encode_coordinate(b, v) for v in x[:channels]],
            "unrounded_error_upper_ppm": ceiling_root(10**12 * raw_error),
            "compact_error_upper_ppm": ceiling_root(10**12 * compact_error),
            "packet_sha256": sha256(packet).hexdigest()}


def clamped_sample():
    # The frozen fixed-sample fixture gives the group/all-row count ratio 515/514.
    b = 137
    v = dyadic(b) - 1
    rep = PRIOR["representative"](PRIOR["label"](v.numerator, v.denominator))
    y = rep * F(515, 514)
    assert y > dyadic(b)
    wire = encode_head(b, [(-1) ** j * y for j in range(DIMENSION)])
    _, decoded = decode_head(wire)
    assert decoded == [(-1) ** j * dyadic(b) for j in range(DIMENSION)]
    assert F(1, v) < TOLERANCE
    return {"value_width": b, "clamped_coordinates": DIMENSION,
            "head_bytes": len(wire), "positive_endpoint_code": encode_coordinate(b, y),
            "negative_endpoint_code": encode_coordinate(b, -y), "packet_sha256": sha256(wire).hexdigest()}


def subnormal_bound(b):
    v = F(1, (1 << b) - 1)
    n = 1 << 21
    truth = v / n
    issued = decode_coordinate(b, encode_coordinate(b, truth))
    assert issued == dyadic(-b - 20)
    relative_sq = (issued - truth) ** 2 / (v * v / n)
    assert relative_sq == dyadic(-21) * (1 - dyadic(1 - b)) ** 2
    return {"b": b, "true_grid_squared_error_over_RMS2": str(relative_sq),
            "squared_upper_bound": str(dyadic(-21))}


def packing_lower_bound(b):
    second = dyadic(1 - b)
    prior_upper = 0
    for exponent in range(1 - b, b):
        first = dyadic(exponent)
        assert max(raw_width(first), raw_width(second)) == b
        assert first**2 + second**2 <= 4 * first**2
        lo, hi = [(1 + sign * 2 * TOLERANCE) * first for sign in (-1, 1)]
        assert prior_upper < lo
        prior_upper = hi
    messages = 2 * b - 1
    return {"b": b, "disjoint_required_messages": messages,
            "fixed_length_total_bits_lower_bound": (messages - 1).bit_length()}


def main():
    # Per-coordinate normalized squared error is at most 2^-21. Its square
    # root is < .001, including when both normal and subnormal coordinates occur.
    assert dyadic(-22) < dyadic(-21) < F(1, 1000) ** 2
    assert 2 * F(9, 1000) + F(1, 1000) == TOLERANCE
    tiny = dyadic(-200)
    mixed = (F(2, 7), F((1 << 170) - 1, 1031), tiny)
    nonflat = [
        (41, F(0), mixed),
        (40, F(1, 32) - dyadic(-40), tuple(-v for v in mixed)),
        (11, F(1, 32) + dyadic(-40), (F(-5, 13), F((1 << 144) + 1, 1027), F(3, 257))),
        (2, F(1000), (F(0), F(-97, 31), F(1, 2))),
    ]
    fixtures = {
        "single_tiny": physical_fixture([(1, F(0), (tiny,))]),
        "zero_RMS": physical_fixture([(5, F(0), (F(0),)), (3, F(1), (F(0),))]),
        "exact_cancellation": physical_fixture([(3, F(0), mixed), (3, F(0), tuple(-v for v in mixed))]),
        "rare_below_first_midpoint": physical_fixture([(1, F(0), (tiny,)), (1 << 22, F(0), (F(0),))]),
        "rare_at_first_midpoint": physical_fixture([(1, F(0), (tiny,)), ((1 << 22) - 1, F(0), (F(0),))]),
        "rare_above_first_midpoint": physical_fixture([(1, F(0), (tiny,)), ((1 << 22) - 2, F(0), (F(0),))]),
        "nonflat_signed": physical_fixture(nonflat),
    }
    assert fixtures["single_tiny"]["compact_error_upper_ppm"] == 0
    assert fixtures["exact_cancellation"]["output_codes_on_active_channels"] == [0, 0, 0]
    assert [fixtures["rare_" + pos + "_first_midpoint"]["output_codes_on_active_channels"][0]
            for pos in ("below", "at", "above")] == [0, 0, 1]
    return {
        "exhaustive_nearest_and_signed_decoding": [exhaustive_grid(b) for b in (1, 3)],
        "wire_and_rejected_frames": [frame_case(b) for b in (1, 7, 127, 128, 137, 201, 16383, 16384)],
        "physical_issuer_fixtures": fixtures,
        "symmetric_endpoints_from_fixed_sample": clamped_sample(),
        "near_sharp_true_grid_subnormal": subnormal_bound(201),
        "distinct_message_controls": [packing_lower_bound(b) for b in (1, 2, 7, 37, 137, 201, 512)],
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
