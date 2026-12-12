"""Separate reconstruction of the material full-K/selective-V control.

No subject or reviewer module is imported. BF16 decoding, upward norm coding,
finite exponential enclosures and the value gate are reconstructed here.
The output is a cold 128-byte source/index bill, not a runtime measurement.
"""
from __future__ import annotations

import argparse
from bisect import bisect_left
from decimal import Decimal, localcontext, ROUND_FLOOR
import hashlib
import json
from pathlib import Path

import numpy as np

T = 1 << 53
ROOT = Path(__file__).resolve().parents[5]
CAPTURE = ROOT / 'artifacts/kv-cache-reuse/li-k-search/native-screen/capture'


def digest(data):
    return hashlib.sha256(data).hexdigest()


def exact_integer_array(words):
    w = words.astype(np.uint16)
    ex = ((w >> 7) & 255).astype(np.int64)
    assert np.all(ex != 255)
    frac = (w & 127).astype(np.int64)
    mantissa = np.where(ex == 0, frac, 128 + frac)
    powers = np.where(ex == 0, -133, ex - 134)
    nonzero = mantissa != 0
    base = int(powers[nonzero].min()) if nonzero.any() else 0
    shift = np.where(nonzero, powers - base, 0)
    assert int(shift.max()) <= 54
    ints = mantissa << shift
    ints = np.where((w & 32768) != 0, -ints, ints)
    return ints, base


def energy_codes(values):
    v, exponent = exact_integer_array(values)
    bound = int(np.abs(v).max()) ** 2 * v.shape[1]
    if bound < (1 << 63):
        energy = np.sum(v * v, axis=1)
    else:
        energy = np.sum(v.astype(object) ** 2, axis=1)
    alphabet = [(128 + (c % 128)) << (c // 128) for c in range(266 * 128)]
    squares = [s * s for s in alphabet]
    out = []
    for e in energy:
        # BF16 minimum lattice is 2^-133; norm codes use units 2^-140.
        scaled = int(e) << (2 * (exponent + 140))
        out.append(0 if not scaled else alphabet[bisect_left(squares, scaled)])
    return out


def finite_weights(gaps, exponent):
    with localcontext() as ctx:
        ctx.prec = 110
        root = Decimal(128).sqrt()
        sqrt_low, sqrt_high = root.next_minus(), root.next_plus()
        scale = Decimal(2) ** exponent
        memo = {0: T}
        result = []
        for gap in map(int, gaps):
            assert gap >= 0
            if gap not in memo:
                numerator = Decimal(gap) * scale
                x_low = (numerator / sqrt_high).next_minus()
                x_high = (numerator / sqrt_low).next_plus()
                e_low = (-x_high).exp().next_minus()
                e_high = (-x_low).exp().next_plus()
                low = int((e_low * T).next_minus().to_integral_value(rounding=ROUND_FLOOR))
                high = int((e_high * T).next_plus().to_integral_value(rounding=ROUND_FLOOR))
                assert low == high, (gap, low, high)
                memo[gap] = low
            result.append(memo[gap])
        return result


def select_value_rows(low, norms, pool):
    high = [min(T, w + 1) for w in low]
    selected = list(range(pool, len(low)))
    mass = sum(low[i] for i in selected)
    opened_error = sum(high[i] - low[i] for i in selected)
    weighted_norm = sum(low[i] * norms[i] for i in selected)
    energy = sum(low[i] * norms[i] ** 2 for i in selected)
    norm_error = sum((high[i] - low[i]) * norms[i] for i in selected)
    unselected_mass = sum(high[:pool])
    unselected_norm = sum(high[i] * norms[i] for i in range(pool))
    order = sorted(range(pool), key=lambda i: (-high[i], i))
    at = 0
    while True:
        e = unselected_mass + opened_error
        b = unselected_norm + norm_error
        passes = mass > 0 and e <= mass and energy > 0
        passes = passes and (500 * 129 * (mass * b + e * weighted_norm)) ** 2 <= (23 * 128) ** 2 * mass ** 3 * energy
        if passes:
            break
        assert at < pool, 'This checker reproduces the nonzero native-panel control.'
        i = order[at]
        at += 1
        selected.append(i)
        delta = high[i] - low[i]
        unselected_mass -= high[i]
        unselected_norm -= high[i] * norms[i]
        mass += low[i]
        opened_error += delta
        weighted_norm += low[i] * norms[i]
        energy += low[i] * norms[i] ** 2
        norm_error += delta * norms[i]
    return selected


def run(layer, call_index):
    path = CAPTURE / f'layer-{layer:02}.npz'
    with np.load(path) as data:
        n = int(data['query_positions'][call_index]) + 1
        key_words = data['key_words'][:n]
        values = data['value_words'][:n]
        queries = data['query_words'][call_index]
    keys, kg = exact_integer_array(key_words)
    query, qg = exact_integer_array(queries)
    assert int(np.abs(keys).max()) * max(sum(map(abs, map(int, q))) for q in query) < (1 << 63)
    dots = keys @ query.T
    norms = energy_codes(values)
    pool = (n - 64) // 128 * 128
    by_head = []
    floors = []
    for h in range(len(query)):
        low = finite_weights(dots[:, h].max() - dots[:, h], kg + qg)
        floors.append(digest(np.asarray(low, dtype='<u8').tobytes()))
        by_head.append(select_value_rows(low, norms, pool))
    union = sorted(set().union(*map(set, by_head)))
    norms_B = ((2 * n + 127) // 128) * 128
    return {'layer': layer, 'rows': n, 'capture_sha256': digest(path.read_bytes()),
            'pool': pool, 'value_counts_by_head': list(map(len, by_head)),
            'distinct_value_rows': len(union), 'floor_sha256_by_head': floors,
            'value_source_ID_sha256': digest(np.asarray(union, dtype='<u4').tobytes()),
            'all_K_B': 256 * n, 'whole_norm_wire_B': norms_B, 'retained_V_B': 256 * len(union),
            'cold_source_index_B': 256 * (n + len(union)) + norms_B}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    results = [run(layer, 2) for layer in (0, 27)]
    assert [(r['distinct_value_rows'], r['cold_source_index_B']) for r in results] == [(4141, 5287552), (254, 4292480)]
    receipt = {'script_sha256': digest(Path(__file__).read_bytes()), 'calls': results,
               'independent_reconstruction': 'No local-envelope author or reviewer modules imported.'}
    args.output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps(receipt, indent=2, sort_keys=True))
