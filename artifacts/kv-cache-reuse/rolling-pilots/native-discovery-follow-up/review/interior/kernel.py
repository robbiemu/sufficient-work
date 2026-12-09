"""Diagnostic decomposition of the existing root cap on an authenticated complement."""
from argparse import ArgumentParser
import json
import os
from pathlib import Path
import sys

import numpy as np


def parts(root, q, keys, folder, offset):
    phase = int(offset == 255)
    bank = folder / f"physical-7000-{phase}"
    rank = np.fromfile(bank / "rank.bin", dtype="<u2")
    mask = np.ones(len(keys), dtype=bool)
    mask[rank] = False
    omitted = keys[mask]
    paid = json.loads((folder / f"paid-{offset}.json").read_bytes())
    buckets = []
    for h, record in enumerate(paid["per_head"]):
        a, c, matrix, limit, total, power, variance, _ = root.recover((bank / f"header{h}.bin").read_bytes())
        qscaled = q[h] / np.sqrt(128)
        uq = np.rint(np.linalg.solve(matrix, qscaled - a) * (root.QPH / (2 * np.pi))).astype("i8")
        zz = np.rint(((omitted - c) @ matrix) * (root.KEYPH / (2 * np.pi))).astype("i8")
        z = zz * (2 * np.pi / root.KEYPH)
        logw = omitted @ a + (z * z).sum(axis=1) / 2
        units = np.ceil(np.ldexp(root.iv.exp_bounds(logw, root.iv.up(logw + 1e-6))[1], -power)).astype("u8")
        assert int(units.sum()) == total
        zz_live = zz * (root.QPH // root.KEYPH) - uq
        cos, _ = root.trig(zz_live, root.QPH)
        projection = np.prod(((3. + cos) / 4.) ** 4, axis=1)
        analytic_scaled_mean = float(record["C"] * np.dot(units.astype(float) / total, projection))
        buckets.append(dict(head=h, scaled_population_mean=analytic_scaled_mean,
                            scaled_sample_mean=record["mean"], radius=record["tail"], root_cap=record["cap"]))
    return buckets


def main():
    p = ArgumentParser(description=__doc__)
    for label in ("producer", "review", "output"):
        p.add_argument(label, type=Path)
    args = p.parse_args()
    os.environ["K_ROOT_OUTPUT"] = str(args.producer / "frozen-65536-all")
    sys.path.insert(0, str(args.producer / "packet"))
    import finite_root as fr
    with np.load(fr.RAW / "pg19-65536/layer_17.npz", allow_pickle=False) as source:
        key = fr.native(source["k"][:65024, 0])
        queries = fr.native(source["q"][:,:4])
    rows = []
    for cal in ("all", "ruler"):
        for offset in (127, 255):
            for aligned in (False, True):
                folder = args.review / f"replay-{cal}" if aligned else args.producer / f"frozen-65536-{cal}"
                buckets = parts(fr, queries[offset], key, folder, offset)
                rows.append(dict(calibration=cal, offset=offset, aligned=aligned, heads=buckets))
                print(cal, offset, aligned, [(b["scaled_population_mean"], b["radius"]) for b in buckets], flush=True)
    args.output.write_text(json.dumps(rows, indent=2) + "\n")


if __name__ == "__main__":
    main()
