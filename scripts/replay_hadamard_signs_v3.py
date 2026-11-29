#!/usr/bin/env python3
"""Replay shared Walsh signs with exact rational crest bounds."""

from fractions import Fraction

import numpy as np

from replay_hadamard_signs_v2 import main as replay_main
from replay_hadamard_signs_v2 import verify_squared_crest as verify_stored_crest


def verify_squared_crest(rows, signs, bound):
    """Verify a stored row bank with unbounded integer cross-products."""
    if isinstance(bound, Fraction):
        bound = Fraction(int(bound.numerator), int(bound.denominator))
    return verify_stored_crest(rows, signs, bound)


def check_stored_input_audit():
    rows = np.array([[2**30, 2**30]], dtype=np.int64)
    signs = [1, 1]
    bound = Fraction(np.int64(3), np.int64(2))
    try:
        verify_squared_crest(rows, signs, bound)
    except AssertionError:
        pass
    else:
        raise AssertionError("Accepted a squared crest of 2 at NumPy Fraction bound 3/2")
    verify_squared_crest(rows, signs, Fraction(np.int64(2), np.int64(1)))


def main():
    check_stored_input_audit()
    replay_main()


if __name__ == "__main__":
    main()
