"""Reproduce the review's finite-BF16 rejection by both certified readers."""

from argparse import ArgumentParser
from decimal import Decimal, localcontext
import json
from pathlib import Path

import numpy as np

import rolling_replay as rolling


def bf16_words(values):
    return (values.astype("<f4").view("<u4") >> 16).astype("<u2")


def probe(repo, work):
    rolling.modules(repo, work)
    import check_mass_formats as formats
    import coded_value_stream
    from split_values import SplitValues

    count = 192
    tile = 128
    query = np.zeros((6, tile))
    keys = np.zeros((count, tile))
    values = np.zeros_like(keys)
    query[:, 0] = 8
    keys[0, 0] = -128
    values[:, 0] = 1
    values[0, 0] = 2**35

    packed_keys = formats.DeflateCache()
    packed_keys.append(bf16_words(keys[:tile]))
    reader = formats.DeflateReader(packed_keys)
    tape = SplitValues(compress=True)
    tape.append(bf16_words(values[:tile]))
    output, bound, mask, *_ = rolling.rolling(query, reader, keys[tile:], values[tile:], tape)
    assert np.all(bound > rolling.TOLERANCE)
    assert not mask.any()

    key_pages = np.diff(reader.entries.astype("u8") >> 16)
    wire = rolling.CompleteWire(keys, values[tile:], tape, reader.fixed, key_pages)
    wire.split = True
    try:
        coded_value_stream.decision(query, wire, count, rolling.ETA)
    except ArithmeticError as error:
        assert str(error) == "excess pressure"
        failure = str(error)
    else:
        raise AssertionError("complete retry unexpectedly certified this fixture")

    with localcontext() as context:
        context.prec = 85
        weight = (-Decimal(1024) / Decimal(tile).sqrt()).exp()
        mass = count - 1 + weight
        exact = (count - 1 + weight * 2**35) / mass
        rms = ((count - 1 + weight * 2**70) / mass).sqrt()
        error = abs(Decimal(float(output[0, 0])) - exact) / rms
        assert error < Decimal("1e-6")
    return dict(
        status="uncertified",
        rolling_proposed_component=float(output[0, 0]),
        rolling_rejected_bound=float(bound[0]),
        complete_retry_failure=failure,
        decimal_reference_component=str(exact),
        rejected_component_relative_to_original_rms=float(error),
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    print(json.dumps(probe(args.repo, args.work), indent=2))


if __name__ == "__main__":
    main()
