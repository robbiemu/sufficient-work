"""Small representation boundaries and zero-center repair for the growth construction."""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sys

import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "config", "hull", "growth", "out"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    sys.path[:0] = [str(args.hull), str(args.growth)]
    import paired_hull as h
    from growing_fixture import bf16_exact, words
    h.configure(args.repo, args.config)
    q, _, _, _, books, bank, bits = words(h, 128)
    k = np.zeros((128, 128))
    k[0, :8] = 2
    k[1:3, :8] = -1
    writer = h.Writer(books, h.ph.Records(bank, bits), (0, 1))
    writer.write(bf16_exact(k), 128, bf16_exact(np.ones_like(k)))
    record = np.frombuffer(writer.records[128, 0], dtype=h.REGION)
    assert (record["center"] == 0).all() and not writer.disabled
    # A representable BF16 row in the proposed non-sink coordinate interval.
    k[3, 0] = 2.**-24
    off = h.Writer(books, h.ph.Records(bank, bits), (0, 1))
    off.write(bf16_exact(k), 128, bf16_exact(np.ones_like(k)))
    assert "off its fixed dyadic lattice" in off.disabled
    # The periodic first coordinate visits (-8,...,+8)/8 every 17 rows.
    width = 2**21
    count = sum(range(-8, -8 + (width % 17)))
    # The sink replaces -8/8 with 16/8.
    center = Fraction(count + 24, 8*width)
    assert center == Fraction(9, 2**24)
    half = float(np.float16(float(center)))
    assert Fraction(half) == center
    try:
        h.ph.checked_lattice(np.asarray([half]), h.ph.K_SHIFT, "packed region center")
    except h.ph.ReaderDomainError as exc:
        center_error = str(exc)
    else:
        raise AssertionError("the rounded periodic center entered the coarse writer lattice")
    assert h.frontier_width(2**40) == width
    log_growth = .9995*math.log(1 + 1/128 - .003) + .0005*math.log(1/128) + math.log1p(-2.**-69)
    assert log_growth > .002
    args.out.write_text(json.dumps(dict(
        admissible_BF16_off_lattice=off.disabled, periodic_frontier_m=2**40,
        periodic_frontier_width=width, periodic_center=str(center), periodic_error=center_error,
        repaired_first_128_sum=0, example_nonzero_scores=(q[0] @ np.array([k[0],k[1]]).T).tolist(),
        first_checkpoint_log_growth_lower=log_growth
    ), indent=2) + "\n")


if __name__ == "__main__":
    main()
