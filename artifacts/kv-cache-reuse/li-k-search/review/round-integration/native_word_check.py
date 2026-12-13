"""An original-operand check of the two contracts on one native boundary query."""

from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from zipfile import ZipFile
import json
import struct

from check import STUDY, address_sets, npy_words


LAYER, POSITION, HEAD = 27, 16580, 1
METHOD = "whole_prefix_seven"
TARGETS = ("mass_1_over_40", "RMS_value")
TICKS = 1 << 80
MILLION = 10**6


def units(word, mantissa_bits):
    """Represent BF16/FP32 as integers in their respective least positive units."""
    fraction = word & ((1 << mantissa_bits) - 1)
    exponent = (word >> mantissa_bits) & 255
    assert exponent != 255
    magnitude = fraction if exponent == 0 else ((1 << mantissa_bits) + fraction) << (exponent-1)
    return -magnitude if word >> (mantissa_bits+8) else magnitude


def floor_fraction(x):
    return x.numerator // x.denominator


def ceil_fraction(x):
    return -((-x.numerator) // x.denominator)


def weight_ticks(dot_delta, root_floor):
    if dot_delta == 0:
        return TICKS, TICKS
    assert dot_delta < 0
    # BF16 fields use the 2^-133 lattice. root_floor brackets sqrt(128)*2^128.
    numerator = Decimal(dot_delta << 128)
    with localcontext() as context:
        context.prec = 70
        context.rounding = ROUND_FLOOR
        low = numerator / Decimal(root_floor << 266)
        context.rounding = ROUND_CEILING
        high = numerator / Decimal((root_floor+1) << 266)
        # Decimal.exp() is correctly rounded to nearest; adjacent numbers enclose.
        lower = Fraction(low.exp().next_minus())
        upper = Fraction(high.exp().next_plus())
    return max(0, floor_fraction(TICKS*lower)), min(TICKS, ceil_fraction(TICKS*upper))


def norm_ratio_ppm(lower_square, upper_square):
    lower = isqrt(floor_fraction(lower_square * MILLION**2))
    scaled_upper = upper_square * MILLION**2
    upper = isqrt(floor_fraction(scaled_upper))
    if upper**2 < scaled_upper:
        upper += 1
    return [lower, upper]


def check():
    source = STUDY / "seal-boundary"
    directory = source / f"results/layer-{LAYER:02}/full"
    calls = json.loads((directory / "receipt.json").read_bytes())["calls"]
    call = next(c for c in calls if c["position"] == POSITION)
    n = POSITION + 1
    decisions = {r["criterion"]: r for r in call["decisions"] if r["method"] == METHOD}
    addresses = (directory / "addresses.zstreams").read_bytes()
    original_n = 16583
    with ZipFile(source / f"capture/layer-{LAYER:02}.npz") as capture:
        keys = npy_words(capture.read("key_words.npy"), "<u2", (original_n, 128))[:256*n]
        values = npy_words(capture.read("value_words.npy"), "<u2", (original_n, 128))[:256*n]
        positions = npy_words(capture.read("query_positions.npy"), "<u4", (50,))
        at = struct.unpack("<50I", positions).index(POSITION)
        queries = npy_words(capture.read("query_words.npy"), "<u2", (50, 2, 128))
        query = struct.unpack_from("<128H", queries, (2*at+HEAD)*256)

    bf = {w: units(w, 7) for w in range(65536) if ((w >> 7) & 255) != 255}
    q = [bf[w] for w in query]
    dots = [sum(bf[w] * qj for w, qj in zip(row, q, strict=True)) for row in struct.iter_unpack("<128H", keys)]
    maximum = max(dots)
    sqrt_floor = isqrt(128 << 256)
    distinct = {delta: weight_ticks(delta, sqrt_floor) for delta in {v-maximum for v in dots}}
    weights = [distinct[s-maximum] for s in dots]
    d_low = sum(lo for lo, _ in weights)
    d_high = sum(hi for _, hi in weights)
    assert 0 < d_low <= d_high
    n_low, n_high = [0]*128, [0]*128
    energy_low = energy_high = 0
    for row, (lo, hi) in zip(struct.iter_unpack("<128H", values), weights, strict=True):
        assert 0 <= lo <= hi <= TICKS
        energy = 0
        for j, w in enumerate(row):
            v = bf[w] << 16  # Common value and output lattice 2^-149.
            energy += v*v
            if v >= 0:
                n_low[j] += lo*v
                n_high[j] += hi*v
            else:
                n_low[j] += hi*v
                n_high[j] += lo*v
        energy_low += lo*energy
        energy_high += hi*energy
    assert 0 < energy_low <= energy_high
    outcome = {}
    for target in TARGETS:
        decision = decisions[target]
        returned = decision["heads"][HEAD]
        encoded = bytes.fromhex(returned["FP32_words_little_endian_hex"])
        assert len(encoded) == 512 and sha256(encoded).hexdigest() == returned["FP32_sha256"]
        lo2 = hi2 = 0
        for j, (w,) in enumerate(struct.iter_unpack("<I", encoded)):
            x = units(w, 23)
            lower = min(d_low*x, d_high*x) - n_high[j]
            upper = max(d_low*x, d_high*x) - n_low[j]
            assert lower <= upper
            lo2 += (0 if lower <= 0 <= upper else min(abs(lower), abs(upper)))**2
            hi2 += max(abs(lower), abs(upper))**2
        error = norm_ratio_ppm(Fraction(lo2, d_high*energy_high), Fraction(hi2, d_low*energy_low))
        ids = address_sets(addresses, decision["diagnostic_address_streams"], n)[f"head{HEAD}_retained_order"]
        kept_lo = sum(weights[i][0] for i in ids)
        kept_hi = sum(weights[i][1] for i in ids)
        miss_lo, miss_hi = d_low - kept_lo, d_high - kept_hi
        mass_lo = Fraction(miss_lo, miss_lo + kept_hi)
        mass_hi = Fraction(miss_hi, miss_hi + kept_lo)
        outcome[target] = {"retained_rows": len(ids),
                           "omitted_fraction_ppm_outward": [floor_fraction(MILLION*mass_lo), ceil_fraction(MILLION*mass_hi)],
                           "issued_error_over_original_RMS_ppm_outward": error,
                           "FP32_words_sha256": sha256(encoded).hexdigest()}
    assert outcome[TARGETS[0]]["omitted_fraction_ppm_outward"][1] <= 25000
    assert outcome[TARGETS[0]]["issued_error_over_original_RMS_ppm_outward"][0] > 50000
    assert outcome[TARGETS[1]]["issued_error_over_original_RMS_ppm_outward"][1] < 50000
    return {"layer": LAYER, "zero_based_position": POSITION, "head_in_group": HEAD, "method": METHOD,
            "visible_rows": n, "distinct_exact_dots": len(distinct), "outcomes": outcome}


if __name__ == "__main__":
    print(json.dumps(check(), sort_keys=True, indent=2))
