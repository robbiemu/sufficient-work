"""Check whether prior native layer-zero queries can cheaply supply tight mass bounds."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np


def run(args):
    base = args.repo / "artifacts/kv-cache-reuse"
    sys.path.insert(0, str(base / "centered-regions"))
    from replay_joint import configure

    rg = configure(args.repo)
    ci = rg.ci
    manifest = json.loads(args.manifest.read_bytes())
    inverse = ci._inverse_sqrt_bounds(128)[1]
    histories = []
    for row in manifest["prompts"]:
        m, ids, _, _, raw_queries, raw_keys, _, hashes = rg.load_inputs(
            args.repo, row, args.captures, args.stores)
        tokens = np.load(args.captures / row["id"] / "token_ids.npy", allow_pickle=False)
        assert rg.digest(tokens.astype("<u4")) == row["token_ids_sha256_le_u32"]
        token = tokens[row["query_positions"]]
        priors = np.broadcast_to(np.arange(len(token)), (len(token), len(token)))
        prior = priors < priors.T
        repetition = prior & (token[:, None] == token[None, :])
        history = dict(id=row["id"], workload=row["workload"], stores=hashes,
                       query_sha256=rg.digest(raw_queries), groups=[])
        for g in (0, 1):
            q = rg.decode(raw_queries[:, 6*g:6*(g+1)])
            k = rg.decode(raw_keys[:m, g])
            cap = ci.norm_bounds(k)[1]
            by_class = np.zeros(int(ids.max()) + 1)
            np.maximum.at(by_class, ids, cap)
            differences = q[:, None] - q[None, :]
            abs_diff = ci.up(np.abs(differences))
            drift = ci.up(ci.norm_bounds(abs_diff)[1] * inverse)
            worst = drift.max(axis=-1)
            any_prior = np.where(prior, worst, np.inf)
            same_token = np.where(repetition, worst, np.inf)
            group = []
            for off in range(1, len(token)):
                nearest = int(np.argmin(any_prior[off]))
                record = dict(offset=off, nearest=nearest,
                              closest_gamma=ci.up(worst[off, nearest] * by_class.max()).item(),
                              closest_median_gamma=ci.up(worst[off, nearest] * np.median(by_class)).item())
                if np.any(repetition[off]):
                    matched = int(np.argmin(same_token[off]))
                    record.update(previous_same=matched,
                                  same_gamma=ci.up(worst[off, matched] * by_class.max()).item(),
                                  same_median_gamma=ci.up(worst[off, matched] * np.median(by_class)).item())
                group.append(record)
            history["groups"].append(group)
        histories.append(history)
    report = dict(source_sha256=rg.sha(__file__), manifest_sha256=rg.sha(args.manifest), histories=histories)
    rg.write(args.output, report)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "manifest", "captures", "stores", "output"):
        p.add_argument(name, type=Path)
    run(p.parse_args())
