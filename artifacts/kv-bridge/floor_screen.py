"""Optimistic appendable-page control variate screen on the frozen seventh panel."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from replay_li_levels import GRID, decode, leaves


def floors(log_weights, width, log_profile=None):
    heads, pool = log_weights.shape
    grouped = log_weights.reshape(heads, -1, width)
    if log_profile is None:
        return np.broadcast_to(grouped.min(axis=-1, keepdims=True), grouped.shape).reshape(heads, pool)
    profile = log_profile.reshape(grouped.shape)
    # This exact log-ratio minimum is granted as an offline oracle.
    return (profile + (grouped - profile).min(axis=-1, keepdims=True)).reshape(heads, pool)


def l1_base(log_weights, width, log_profile=None):
    """Grant the scalar minimizing the absolute residual mass in each region."""
    heads, pool = log_weights.shape
    grouped = log_weights.reshape(heads, -1, width)
    if log_profile is None:
        median = np.sort(grouped, axis=-1)[:, :, width // 2:width // 2 + 1]
        return np.broadcast_to(median, grouped.shape).reshape(heads, pool)
    profile = log_profile.reshape(grouped.shape)
    ratio = grouped - profile
    order = np.argsort(ratio, axis=-1, kind="stable")
    normalized = np.exp(profile - profile.max(axis=-1, keepdims=True))
    sorted_profile = np.take_along_axis(normalized, order, axis=-1)
    cumulative = sorted_profile.cumsum(axis=-1)
    median_pos = (cumulative < .5 * cumulative[:, :, -1:]).sum(axis=-1, keepdims=True)
    median_index = np.take_along_axis(order, median_pos, axis=-1)
    median_ratio = np.take_along_axis(ratio, median_index, axis=-1)
    return (profile + median_ratio).reshape(heads, pool)


def price(logw, log_anchor, stop, uniforms, width, signed=False):
    weights = np.exp(logw)
    if signed:
        base = np.exp(l1_base(logw, width, log_anchor))
        residual = np.abs(weights - base)
    else:
        log_floor = np.minimum(logw, floors(logw, width, log_anchor))
        base = np.exp(log_floor)
        residual = weights * -np.expm1(log_floor - logw)
        assert np.allclose(base + residual, weights, rtol=5e-14, atol=4 * np.nextafter(0., 1.))
    tau = GRID[stop, None]
    required = (residual >= tau * uniforms).any(axis=0)
    upper = residual.reshape(6, -1, width).max(axis=-1)
    possible = (upper[:, :, None] >= tau[:, :, None] * uniforms.reshape(-1, width)).any(axis=0).ravel()
    assert np.all(possible | ~required)
    return {
        "base_mass_fractions": (base.sum(axis=1) / weights.sum(axis=1)).tolist(),
        "absolute_residual_mass_fractions": (residual.sum(axis=1) / weights.sum(axis=1)).tolist(),
        "residual_sample_rows_at_original_levels": int(required.sum()),
        "residual_candidates_at_original_levels": int(possible.sum()),
    }


def replay(captures, manifest, baseline, signed):
    for pidx, prompt in enumerate(manifest["prompts"]):
        for name, expected_hash in prompt["layer_file_sha256"].items():
            path = captures / prompt["id"] / name
            assert hashlib.sha256(path.read_bytes()).hexdigest() == expected_hash
            layer = int(path.stem.split("_")[-1])
            with np.load(path, allow_pickle=False) as input:
                queries, keys, positions = input["q"], input["k"], input["query_positions"]
            for group in range(2):
                k = decode(keys[:, group])
                permutations = {}
                for offset in manifest["primary_offsets"]:
                    position = int(positions[offset])
                    original = baseline[prompt["id"], layer, group, position]
                    n, pool = original["n"], original["pool"]
                    if pool not in permutations:
                        permutations[pool] = leaves(k[:pool], spatial=True)[0]
                    orders = {"temporal": np.arange(pool), "spatial": permutations[pool]}
                    q = decode(queries[offset, group * 6:(group + 1) * 6])
                    dots = q @ k[:n].T / math.sqrt(128)
                    logw = dots[:, :pool] - dots.max(axis=1, keepdims=True)
                    seed = np.random.SeedSequence([7, pidx, layer, group, position])
                    uniforms = 1 - np.random.default_rng(seed).random(pool)
                    stop = np.asarray(original["levels"])
                    orig_mask = (np.exp(logw) >= GRID[stop, None] * uniforms).any(axis=0)
                    assert int(orig_mask.sum()) == original["sampled_rows"]
                    profile = None
                    if offset > 0:
                        previous_q = decode(queries[offset-1, group * 6:(group + 1) * 6])
                        previous_score = previous_q @ k[:pool].T / math.sqrt(128)
                        profile = previous_score - previous_score.max(axis=1, keepdims=True)
                    variants = {}
                    for layout, order in orders.items():
                        for width in ((32, 128) if signed else (4, 8, 32, 128)):
                            variants[f"{layout}-{width}-constant"] = price(
                                logw[:, order], stop=stop, uniforms=uniforms[order],
                                width=width, log_anchor=None, signed=signed,
                            )
                            if profile is not None:
                                variants[f"{layout}-{width}-anchor"] = price(
                                    logw[:, order], stop=stop, uniforms=uniforms[order],
                                    width=width, log_anchor=profile[:, order], signed=signed,
                                )
                    yield {"prompt": prompt["id"], "workload": prompt["workload"], "layer": layer,
                           "group": group, "position": position, "n": n, "pool": pool,
                           "old_samples": original["sampled_rows"], "variants": variants}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("captures", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--signed", action="store_true")
    args = parser.parse_args()
    manifest_bytes = args.manifest.read_bytes()
    manifest_sha = hashlib.sha256(manifest_bytes).hexdigest()
    archive = json.loads(gzip.decompress(args.receipt.read_bytes()))
    assert archive["manifest_sha256"] == manifest_sha
    baseline = {(r["prompt"], r["layer"], r["group"], r["position"]): r
                for r in archive["rows"] if r["epsilon"] == .05}
    rows = list(replay(args.captures, json.loads(manifest_bytes), baseline, args.signed))
    assert len(rows) == len(baseline)
    args.output.write_text(json.dumps({"manifest_sha256": manifest_sha, "rows": rows}, indent=2) + "\n")


if __name__ == "__main__":
    main()
