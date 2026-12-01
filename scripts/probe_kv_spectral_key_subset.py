#!/usr/bin/env python3
"""Size subset spectral checks on three fixed queries from the full Gram replay."""

import argparse
from contextlib import nullcontext
from functools import partial
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import replay_kv_spectral_key_boxes as full
from kv_boxed_value_pages import plus_hi
from kv_cert_intervals import norm_bounds, positive_sum_bounds, up
from kv_guarded_e8_values import positive_product
from replay_kv_selective_lattice import identity
from replay_kv_spectral_key_boxes import NearThreshold, spectral_key_error


PRIOR = "kv_decoder_spectral_key_boxes_16k.json"
PRIOR_SHA = "f664c09d14ee406e738ebcbc188d26a6537b1da163593a4cca6064664cf5b8ba"
SAMPLE = (
    ("follow-up", "pg19", "pg19-test-8197", 19, 16384, 0),
    ("follow-up", "pg19", "pg19-test-7987", 12, 16387, 0),
    ("original", "ruler", "ruler-niah_multikey_1-seed-06", 22, 15676, 1),
)


class SubsetCheck(NearThreshold):
    def __init__(self, fixed_split, limit):
        super().__init__(fixed_split)
        self.limit = limit

    def __call__(self, lo, hi, values, header, opened):
        def key_error(points, output, radius):
            # The old reader retains each represented row's outward norm.
            # Charge the whole complement with a triangle bound, even if
            # its rows have tiny weights or no point was copied into the Gram.
            size = up(values.decoded_norms + norm_bounds(output)[1])
            triangle = positive_product(radius, size)
            order = np.argsort(-triangle, kind="stable")
            used, rest = order[:self.limit], order[self.limit:]
            subset = spectral_key_error(points[used], output, radius[used])
            tail = positive_sum_bounds(triangle[rest])[1]
            return plus_hi(subset, tail)

        with patch.object(full, "spectral_key_error", key_error):
            return super().__call__(lo, hi, values, header, opened)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("traces", "follow-up", "short-library", "long-library", "mixed-library", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    args = parser.parse_args()
    args.scope = "frontier"
    raw = (args.artifacts / PRIOR).read_bytes()
    if sha256(raw).hexdigest() != PRIOR_SHA:
        raise ValueError("changed full spectral reference")
    old = {identity(g): g for g in json.loads(raw)["groups"]}
    jobs = {identity(row): row for rows in full.selected(args.artifacts) for row in rows}
    groups = []
    limits = (0, 512, 2048)
    for index, key in enumerate(SAMPLE):
        r = old[key]
        result = {k: v for k, v in r.items() if k != "methods"}
        result["methods"] = {}
        for k in limits[index:] + limits[:index]:
            replace = patch.object(full, "NearThreshold", partial(SubsetCheck, limit=k)) if k else nullcontext()
            with replace:
                entry, = full.replay((args, [jobs[key]]))
            observed = {}
            for policy in ("spectral_split_joint", "spectral_compact_fine_joint"):
                m = entry["methods"][policy]
                if k == 0 and any(m[s] != r["methods"][policy][s] for s in
                                  ("certified", "backing_bytes", "opened_keys", "opened_values", "dense_error")):
                    raise ArithmeticError("full Gram decisions differ from the pinned ledger")
                observed[policy] = m
            result["methods"][str(k) if k else "all"] = observed
        groups.append(result)
        print(f"{index + 1}/{len(SAMPLE)} complete", flush=True)
    args.output.write_text(json.dumps(dict(full_ledger_sha256=PRIOR_SHA, groups=groups), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
