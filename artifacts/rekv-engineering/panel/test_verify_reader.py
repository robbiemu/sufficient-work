"""CPU regression for the native reader verifier's exact-zero requirement."""

from types import SimpleNamespace

import numpy as np
import torch

from verify_reader import check, oracle


def test_zero_value_cache_requires_exact_zero():
    q = np.zeros((6, 128), dtype=np.uint16)
    k = np.zeros((128, 128), dtype=np.uint16)
    k[0, 0] = 0x3f80
    v = np.zeros_like(k)
    v[::2, 0] = 0x8000
    reference = oracle.Capture("synthetic", 10, (q, k, v, len(k), ""))

    words = q.copy()
    words[:, 1] = 0x8000
    output = torch.from_numpy(words.view(np.int16)).view(torch.bfloat16)
    group = SimpleNamespace(read=lambda: output, pressure=torch.zeros(len(q)))
    returned, enclosure = check(group, reference)
    np.testing.assert_array_equal(returned, words)
    np.testing.assert_array_equal(enclosure, np.zeros(len(q)))

    output[0, 0] = 1.
    with np.testing.assert_raises_regex(ArithmeticError, "nonzero output on an all-zero value cache"):
        check(group, reference)


if __name__ == "__main__":
    test_zero_value_cache_requires_exact_zero()
    print("Native reader zero-value check passed")
