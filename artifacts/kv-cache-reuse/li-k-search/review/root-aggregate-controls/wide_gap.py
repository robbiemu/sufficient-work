"""Separate root reproduction of the frozen aggregate evaluator's wide-gap limit."""

from decimal import Decimal, localcontext
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np


SEARCH = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(SEARCH / "aggregate-mass"))
import moment
from progressive import Reader, seal, DESC


def main():
    # Construct the exact BF16 words directly, without conversion from float32.
    key = np.zeros((128, 128), dtype="<u2")
    key[::2, 0], key[1::2, 0] = 0xBF80, 0x3F80
    key[0, 1] = 0x3200  # 2^-27, orthogonal to the query's small coordinate.
    query = np.zeros((2, 128), dtype="<u2")
    query[:, 0], query[:, 2] = 0x3F80, 0x3200
    block, exponent = seal(key)
    qe = moment.native_grid(query)
    assert exponent == qe == -27
    q = moment.integers(query, qe)
    maximum = np.array([1 << 54, 1 << 54], dtype="i8")
    native_gap = 1 << 55
    tick = moment.Tickets(-54).point(native_gap)[0]
    with localcontext() as ctx:
        ctx.prec = 120
        observed = int(((-Decimal(2) / Decimal(128).sqrt()).exp()) * (1 << 53))
    assert observed == tick == 7547734707282599
    reader = Reader(SimpleNamespace(header=moment.aligned(DESC.pack(b"LP01", 128, exponent)),
                                    blocks=[block]), q, exponent, True)
    summary = moment.wire(16, [moment.block_summary(key, block, 16)])
    expanded_gap = 31 * (1 << 63)
    assert expanded_gap.bit_length() == 68 and expanded_gap > (1 << 64) - 1
    try:
        moment.group_bounds(summary, reader, maximum, qe)
    except IndexError as error:
        result = {"original_word_dot_gap": native_gap, "native_floor_ticket": tick,
                  "expanded_proxy_gap": expanded_gap, "expanded_gap_bits": 68,
                  "supported_radix_bits": 64, "exception": type(error).__name__,
                  "message": str(error), "certificate_emitted": False}
    else:
        raise AssertionError("The frozen wide-gap boundary no longer reproduces")
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
