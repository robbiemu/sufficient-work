"""Regress two independent-review findings in the paid monotone prototype."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "alternatives"))
from chain import BF_UNIT, DIMENSION, Purchaser, SOURCE_ROW, snapshot
from chain_replay import audit
from hits import collect
from prefix_compare import adaptive_query, prefix_query, seal_checkpoints


def main():
    rows = np.zeros(2, dtype=SOURCE_ROW)
    rows["key"][1, 0] = 0xbf80
    rows["value"][1, 0] = 0x3f80
    raw, data, _ = seal_checkpoints(rows, 1)
    q = (2048 * BF_UNIT,) + (0,) * (DIMENSION - 1)
    output, _ = adaptive_query(Purchaser(raw), Purchaser(data), q)
    assert not output.any()
    result = audit(rows, q, output)
    assert result["RMS_error_ratio_upper"] == "0.000000000001"

    rows["key"][1, 0] = 0x3f80
    raw, data, _ = seal_checkpoints(rows, 1)
    array_q = np.zeros(DIMENSION, dtype=np.int64)
    array_q[0] = 1
    for reader in (prefix_query, adaptive_query):
        actual, actual_details = reader(Purchaser(raw), Purchaser(data), array_q)
        expected, expected_details = reader(Purchaser(raw), Purchaser(data), tuple(map(int, array_q)))
        assert np.array_equal(actual, expected) and actual_details == expected_details
        try:
            reader(Purchaser(raw), Purchaser(data), array_q[:-1])
        except ValueError as exc:
            assert str(exc) == "a query has 128 coordinates"
        else:
            raise AssertionError("invalid query dimension was accepted")
    raw, data, _ = snapshot(rows)
    actual = collect(rows, raw, data, [array_q], [[True]], 42)
    expected = collect(rows, raw, data, [tuple(map(int, array_q))], [[True]], 42)
    assert actual == expected and actual["dense_memberships_matched"] == 2
    print("passed: tiny positive-energy audit; three NumPy query adapters; dimension checks")


if __name__ == "__main__":
    main()
