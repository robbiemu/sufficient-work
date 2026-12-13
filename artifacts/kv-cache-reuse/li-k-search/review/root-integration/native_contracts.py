"""Independent directed-Decimal check of two native accuracy contracts.

No subject or review arithmetic is imported. NumPy only loads the original
uint16 arrays; BF16 decoding, dot products and value energies use Python ints.
Every transcendental and weighted sum is enclosed with 90-digit Decimal
arithmetic. The emitted FP32 words are inputs, not recomputed approximations.
"""

from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
import hashlib
import json
from pathlib import Path
import struct
import zlib

import numpy as np


STUDY = Path(__file__).resolve().parents[2]
LO = Context(prec=90, rounding=ROUND_FLOOR)
HI = Context(prec=90, rounding=ROUND_CEILING)
MID = Context(prec=90)
ZERO = Decimal(0)


def hash_bytes(data):
    return hashlib.sha256(data).hexdigest()


def grid(words):
    decoded = []
    for word in words.flat:
        word = int(word)
        exponent, fraction = (word >> 7) & 255, word & 127
        assert exponent != 255
        mantissa = (128 + fraction) if exponent else fraction
        if word & 32768:
            mantissa = -mantissa
        decoded.append((mantissa, exponent - 134 if exponent else -133))
    power = min((e for m, e in decoded if m), default=0)
    values = [m << (e - power) if m else 0 for m, e in decoded]
    width = words.shape[-1]
    return [values[i:i + width] for i in range(0, len(values), width)], power


def dyadic(power, context):
    if power >= 0:
        return Decimal(1 << power)
    return context.divide(Decimal(1), Decimal(1 << -power))


def divide_interval(a, b):
    al, ah = a
    bl, bh = b
    assert 0 < bl <= bh
    return (min(LO.divide(x, y) for x in (al, ah) for y in (bl, bh)),
            max(HI.divide(x, y) for x in (al, ah) for y in (bl, bh)))


def sqrt_interval(bounds):
    low, high = bounds
    assert 0 <= low <= high
    return (ZERO if low == 0 else MID.next_minus(MID.sqrt(low)),
            ZERO if high == 0 else MID.next_plus(MID.sqrt(high)))


def square_interval(bounds):
    low, high = bounds
    assert low <= high
    a = ZERO if low <= 0 <= high else min(low.copy_abs(), high.copy_abs())
    b = max(low.copy_abs(), high.copy_abs())
    return LO.multiply(a, a), HI.multiply(b, b)


def display(bounds):
    quantum = Decimal('1e-20')
    return [str(LO.quantize(bounds[0], quantum)),
            str(HI.quantize(bounds[1], quantum))]


def check():
    subject = STUDY / 'seal-boundary'
    relative = ['capture/layer-27.npz', 'results/layer-27/full/receipt.json',
                'results/layer-27/full/addresses.zstreams']
    raw = {name: (subject / name).read_bytes() for name in relative}
    with np.load(subject / relative[0]) as archive:
        position = 16580
        query_index = list(archive['query_positions']).index(position)
        keys, kp = grid(archive['key_words'][:position + 1])
        values, vp = grid(archive['value_words'][:position + 1])
        queries, qp = grid(archive['query_words'][query_index, 1:2])
    query = queries[0]
    dots = [sum(x * y for x, y in zip(row, query)) for row in keys]
    maximum = max(dots)
    scale_low, scale_high = dyadic(kp + qp, LO), dyadic(kp + qp, HI)
    square_root = sqrt_interval((Decimal(128), Decimal(128)))
    weights = []
    for dot in dots:
        difference = Decimal(dot - maximum)
        if difference == 0:
            weights.append((Decimal(1), Decimal(1)))
            continue
        delta = (LO.multiply(difference, scale_high),
                 HI.multiply(difference, scale_low))
        exponent = divide_interval(delta, square_root)
        # Decimal.exp is correctly rounded to nearest, independently of the
        # context's rounding mode. Its adjacent representables enclose it.
        weights.append((MID.next_minus(MID.exp(exponent[0])),
                        MID.next_plus(MID.exp(exponent[1]))))
    denominator = [ZERO, ZERO]
    numerator_low, numerator_high = [ZERO] * 128, [ZERO] * 128
    energy = [ZERO, ZERO]
    for (wl, wh), row in zip(weights, values):
        denominator[0] = LO.add(denominator[0], wl)
        denominator[1] = HI.add(denominator[1], wh)
        norm2 = Decimal(sum(value * value for value in row))
        energy[0] = LO.add(energy[0], LO.multiply(wl, norm2))
        energy[1] = HI.add(energy[1], HI.multiply(wh, norm2))
        for column, value in enumerate(row):
            coefficient = Decimal(value)
            low_weight, high_weight = (wl, wh) if value >= 0 else (wh, wl)
            numerator_low[column] = LO.add(
                numerator_low[column], LO.multiply(low_weight, coefficient))
            numerator_high[column] = HI.add(
                numerator_high[column], HI.multiply(high_weight, coefficient))
    # All value scaling factors here are exact dyadics representable at this
    # precision. Assert that explicitly before using their shared value.
    value_scale = dyadic(vp, LO)
    assert value_scale == dyadic(vp, HI)
    squared_scale = dyadic(2 * vp, LO)
    assert squared_scale == dyadic(2 * vp, HI)
    means = [divide_interval((LO.multiply(a, value_scale),
                              HI.multiply(b, value_scale)), denominator)
             for a, b in zip(numerator_low, numerator_high)]
    rms2 = divide_interval((LO.multiply(energy[0], squared_scale),
                            HI.multiply(energy[1], squared_scale)), denominator)
    assert rms2[0] > 0
    receipt = json.loads(raw[relative[1]])
    call = next(c for c in receipt['calls'] if c['position'] == position)
    answers = []
    for decision in call['decisions']:
        if decision['method'] != 'whole_prefix_seven':
            continue
        stream = decision['diagnostic_address_streams']['head1_retained_order']
        start, length = stream['start_B'], stream['payload_B']
        packed = raw[relative[2]][start:start + length]
        inflater = zlib.decompressobj()
        unpacked = inflater.decompress(packed) + inflater.flush()
        assert inflater.eof and not inflater.unused_data and not inflater.unconsumed_tail
        assert len(unpacked) == 4 * stream['count']
        assert hash_bytes(unpacked) == stream['u32le_sha256']
        retained = set(struct.unpack('<' + 'I' * stream['count'], unpacked))
        assert len(retained) == stream['count'] and max(retained) < len(keys)
        omitted = [ZERO, ZERO]
        for index, (wl, wh) in enumerate(weights):
            if index not in retained:
                omitted[0] = LO.add(omitted[0], wl)
                omitted[1] = HI.add(omitted[1], wh)
        mass = divide_interval(omitted, denominator)
        head = decision['heads'][1]
        output = bytes.fromhex(head['FP32_words_little_endian_hex'])
        assert len(output) == 512 and hash_bytes(output) == head['FP32_sha256']
        exact_output = [Decimal.from_float(f) for f in struct.unpack('<128f', output)]
        error2 = [ZERO, ZERO]
        for emitted, (mean_low, mean_high) in zip(exact_output, means):
            term = square_interval((LO.subtract(emitted, mean_high),
                                    HI.subtract(emitted, mean_low)))
            error2[0] = LO.add(error2[0], term[0])
            error2[1] = HI.add(error2[1], term[1])
        relative_error = sqrt_interval(divide_interval(error2, rms2))
        if decision['criterion'] == 'mass_1_over_40':
            assert mass[1] < Decimal('0.025')
            assert relative_error[0] > Decimal('0.05')
        else:
            assert decision['criterion'] == 'RMS_value'
            assert relative_error[1] < Decimal('0.05')
        answers.append({
            'criterion': decision['criterion'], 'retained_rows': len(retained),
            'retained_order_u32le_sha256': stream['u32le_sha256'],
            'FP32_sha256': head['FP32_sha256'],
            'ordinary_omitted_fraction': display(mass),
            'actual_emitted_error_over_original_weighted_RMS': display(relative_error),
        })
    assert len(answers) == 2
    return {
        'description': 'Independent exact-BF16 dots and directed Decimal exp/sqrt/sums',
        'decimal_precision': 90, 'layer': 27, 'head': 1, 'position': position,
        'causal_rows': len(keys), 'distinct_original_dots': len(set(dots)),
        'input_sha256': {name: hash_bytes(raw[name]) for name in relative},
        'integer_grid_exponents': {'K': kp, 'Q': qp, 'V': vp},
        'original_weighted_RMS': display(sqrt_interval(rms2)),
        'decisions': answers,
        'scope': 'One original native call; verifies distinct contracts, not a certificate failure',
    }


if __name__ == '__main__':
    print(json.dumps(check(), indent=2, sort_keys=True))
