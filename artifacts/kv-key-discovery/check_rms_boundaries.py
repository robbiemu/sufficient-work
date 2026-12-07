#!/usr/bin/env python3
"""Exercise finite BF16 cases outside the decoder panel."""
import numpy as np

from kv_cert_intervals import norm_bounds
from retained_rms import retained_value


def check(q, keys, values, expect):
    lo, hi = norm_bounds(values)
    output, pressure = retained_value(q, keys, values, lo, hi.max(), np.zeros(len(q)))
    assert np.allclose(output, expect) and np.all(pressure <= .05)


q = np.full((6, 128), 2. ** 50)
keys = np.full((2, 128), 2. ** 50)
zeros = np.zeros((2, 128))
weights = np.arange(256, dtype=float).reshape(2, 128) / 128
check(q, keys, zeros, zeros[0])
check(q, keys, weights, weights.mean(0))

# The only nonzero value has a weight below the exponential floor.
separated = np.r_[np.full((1, 128), 1.), np.zeros((1, 128))]
one_signal = zeros.copy()
one_signal[-1, 0] = 1.
check(np.full((6, 128), 128.), separated, one_signal, zeros[0])
print("Zero values, common-offset scores, and underflowed RMS fixtures pass.")
