#!/usr/bin/env python3
"""Bound ordinary mass on every unpaid key from the summaries already read."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_exact import terminal_payment, outward_weight
from exact_slack import prepared, wire, prior, ref, IDENTITY


def bounds(capture, exact_receipt, output):
    results = []
    for (writer, q, k, v, row, native, split, directed, seals), evidence in zip(
            prepared(capture), exact_receipt["exact_slack"]):
        m = row["m"]
        klow, khigh = prior.scores(q, prior.decode(k))
        plow = klow.max(axis=1)
        stage = np.asarray(directed["stops"])
        seed = ref.seed_for(tuple(row[f] for f in IDENTITY), 0)
        tape = ref.ClockForest(ref.dyadic_roots(m), seed).complete(m)
        coarse, fine = wire.live_caps(writer, khigh[:, :m])
        packed = np.frombuffer(bytes(writer.buckets), dtype=wire.RECORD)
        members = ((packed["members"][:, None] & wire.BITS) != 0).reshape(-1, 2, wire.LEAF)
        examples = []
        for record in evidence["runs"]:
            d = record["delta_logits"]
            if d not in (0., 1., 2., 3.):
                continue
            top, leaf = (prior.up(coarse + d), prior.up(fine + d)) if d else (coarse, fine)
            proposals, pivot, reads = terminal_payment((top, leaf), members, plow, tape, stage, m)
            paid = proposals | pivot
            assert prior.sha(paid.tobytes()) == record["paid_key_mask_sha256"]
            paid_full = np.concatenate((paid, np.ones(len(k)-m, dtype=bool)))
            phi = khigh[:, paid_full].max(axis=1)
            # The paid score intervals and pivot suffice for all paid weights.
            ex = np.minimum(0., prior.down(klow[:, paid_full] - phi[:, None]))
            known = prior.pos_sum(prior.exp_bounds(ex, ex)[0])[0]
            # Never consult unbought fine records. Every bought block can
            # subtract its purchased rows from its two bucket member counts.
            cap_top = np.repeat(top, wire.PAGE // wire.LEAF, axis=1)
            cap_bucket = np.minimum(leaf.reshape(len(q), -1, 2)[:, reads, :], cap_top[:, reads, None])
            unknown = ~paid.reshape(-1, wire.LEAF)
            leaves = (unknown[reads, None, :] & members[reads]).sum(axis=-1)
            coarse_terms = prior.up(outward_weight(cap_top[:, ~reads], plow) *
                                    unknown[~reads].sum(axis=-1)[None, :])
            fine_weights = outward_weight(cap_bucket.reshape(len(q), -1), plow)
            fine_terms = prior.up(fine_weights * leaves.ravel()[None, :])
            cap = prior.pos_sum(np.concatenate((coarse_terms, fine_terms), axis=1))[1]
            fraction = prior.up(cap / prior.down(known + cap))
            assert np.all(np.asarray(record["unopened_ordinary_mass_fraction"]) <= fraction)
            examples.append(dict(delta=d, lower_known_mass=known.tolist(), upper_unread_mass=cap.tolist(),
                                 upper_unread_ordinary_fraction=fraction.tolist(),
                                 empirical_unread_fraction=record["unopened_ordinary_mass_fraction"]))
        results.append(dict(offset=row["offset"], exact_postwalk_unread_ordinary=examples))
    prior.save_json(output, results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("exact_receipt", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    bounds(args.capture, json.loads(args.exact_receipt.read_bytes()), args.output)

