"""Check the actual dense completion against independent MPFR weights on seal 127."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import sys

import numpy as np

from inputs import inputs
from terminal import dense


def fixed(weights, ceiling):
    def quantize(x):
        n, d = float(x).as_integer_ratio()
        num = n << 64
        return -(-num // d) if ceiling else num // d
    return np.fromiter((quantize(x) for x in weights.flat), dtype=object,
                       count=weights.size).reshape(weights.shape)


def ceil_sqrt_scaled(x, digits):
    num = x.numerator * 10**(2*digits)
    den = x.denominator
    root = isqrt(num // den)
    return root + (root*root*den < num)


def check(raw, library):
    repo = Path.cwd()
    audit_dir = repo / "artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/review/grants"
    sys.path.insert(0, str(audit_dir))
    import audit
    q, k, v, sealed = inputs(raw, "pg19-65536", 127)
    y = dense(q, k, v)
    # The archived independent reviewer contracts checked int64 operands, uses
    # directed 192-bit MPFR exponentials, and encloses conversion to binary64.
    qwords = (q.astype("<f4").view("<u4") >> 16).astype("<u2")
    key_ints, key_shift = audit.integer_operands(k)
    dots, power = audit.exact_dot(qwords, key_ints, key_shift)
    del key_ints
    lo, hi = audit.mpfr_reader(library)(dots-dots.max(axis=1)[:, None], power)
    lower, upper = fixed(lo, False), fixed(hi, True)
    den = lower.sum(axis=1)
    widths = upper.sum(axis=1) - den
    value_ints, value_shift = audit.integer_operands(v)
    maxv = np.abs(value_ints).max(axis=0)
    numer = np.zeros((4, 128), dtype=object)
    energy = np.zeros(4, dtype=object)
    for start in range(0, len(v), 256):
        stop = min(start + 256, len(v))
        block = value_ints[start:stop].astype(object)
        weights = lower[:, start:stop]
        numer += weights @ block
        energy += weights @ (block * block).sum(axis=1)
    uppers = []
    for h, vector in enumerate(y):
        residual2 = Fraction(0)
        for j, coord in enumerate(vector):
            z = Fraction(float(coord)) * (1 << value_shift)
            residual = abs(numer[h, j] - den[h]*z) + widths[h]*(int(maxv[j])+abs(z))
            residual2 += residual**2
        if energy[h]:
            bound_squared = residual2 / (den[h] * energy[h])
            assert bound_squared < Fraction(1, 10000)
        else:
            assert not vector.any() and not value_ints.any()
            bound_squared = Fraction(0)
        uppers.append(ceil_sqrt_scaled(bound_squared, 12))
    return dict(case="smollm3/pg19-65536", layer=17, kv_group=0, seal=127,
                visible=len(k), sealed=sealed, input_layer_sha256="539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495",
                fp32_sha256=sha256(y.tobytes()).hexdigest(),
                per_head_fp32_sha256=[sha256(row.tobytes()).hexdigest() for row in y],
                relative_weighted_rms_upper_numerators=uppers, upper_denominator=10**12)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("raw", type=Path, help="parent of pg19-65536")
    ap.add_argument("library", type=Path, help="compiled archived review/grants/weights.c")
    options = ap.parse_args()
    print(json.dumps(check(options.raw, options.library), indent=2, sort_keys=True))

