"""One admissible coefficient vector can understate a known one-row BF16 mass."""
import argparse
from fractions import Fraction
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    for arg in ("repo", "packet", "out"):
        ap.add_argument(arg, type=Path)
    args = ap.parse_args()
    assert __debug__
    sys.path.insert(0, str(args.packet.resolve()))
    spec = importlib.util.spec_from_file_location("tested_reader", args.packet/"dither_mass.py")
    reader = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reader)
    reader.setup(args.repo)
    # A complete physical page with one omitted all-zero key, a paid zero pivot,
    # and one retained upper endpoint that sets Delta=1 in five coordinates.
    q = np.zeros((1,128))
    q[0,:5] = -1
    native = np.zeros((129,128), dtype="<u2")
    native[0,:5] = 0x3F80
    ids = np.arange(127)
    paid = reader.raw_subset(q, native, ids, 128, 129)
    assert paid["exact_dots"][0] == 0
    width = np.ones(128, dtype="u1")
    width[-32:] = 2
    basis = (np.eye(128, dtype="i2")*512).astype("<i2")
    projected_rails = np.zeros((2,128),dtype="<i2")
    projected_rails[1,:5] = 64
    rank = ids.astype("<u2").tobytes() + bytes(2)
    assert len(rank) == 256
    # Rows have exact snapped y=0 in every coordinate of the omitted key.
    # Subtractive encoding publishes zero codes for every possible digit.
    codes = bytes(128)
    descriptor = np.array([0,128,127,512,256,256,128,128,1],dtype="<u8").tobytes() + bytes(48)+bytes(8)
    record = dict(descriptor=descriptor, ranks=[rank,rank], rails=projected_rails.tobytes(),
                  codes=[codes,codes], native=np.stack((native[127],native[0])).astype("<u2").tobytes())
    cap, trace = reader.upper(q,basis.tobytes(),width.tobytes(),[record],0,paid["pivot_low"])
    assert len(cap) == 1 and cap[0] < 1 and trace["largest_individual_cap"][0] < 1
    # Uniformity of five distinct projected addresses makes their simultaneous
    # all-zero digits have probability 2^-80 under a genuine independent seed.
    z_upper = Fraction(183,50)
    ratio2_after_snap_allowance = 15*(1-Fraction(3,1 << 16))**2
    assert ratio2_after_snap_allowance > z_upper**2
    receipt = dict(seed_hex=bytes(48).hex(), native_rows=129, pool=128, omitted_row=127,
                   retained_pivot_row=int(paid["winners"][0]), weighted_coordinates=5,
                   independent_true_weight=1, native_ordinary_upper=cap[0],
                   native_individual_upper=trace["largest_individual_cap"][0],
                   finite_failure_event_probability_lower="2^-80",
                   standardized_square_even_after_snap_correction=str(ratio2_after_snap_allowance))
    with args.out.open("x") as f:
        json.dump(receipt, f, indent=2)
        f.write("\n")
    print(json.dumps(receipt))


if __name__ == "__main__":
    main()
