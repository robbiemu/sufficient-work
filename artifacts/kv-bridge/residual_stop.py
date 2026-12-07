"""Li-style replay with an exact known positive base and an oracle residual cap."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from floor_screen import floors
from replay_li_levels import GRID, L, LG, chernoff, decode, leaves


def residual_stop(weights, base, values, squared, uniforms):
    m = len(uniforms)
    vmax = math.sqrt(squared[:m].max())
    residual = weights[:m] - base
    assert np.all(residual >= 0)
    ds = weights[m:].sum() + base.sum()
    ns = weights[m:] @ values[m:] + base @ values[:m]
    qs = weights[m:] @ squared[m:] + base @ squared[:m]
    denom = weights.sum()
    truth = weights @ values / denom
    rms = math.sqrt(weights @ squared / denom)
    if residual.max() == 0:
        out = ns / ds
        return -1, float(np.linalg.norm(out - truth) / rms)

    heavy = np.argsort(-residual, kind="stable")
    shifted = residual / uniforms
    tested = np.argsort(-shifted, kind="stable")
    heavy_count = np.searchsorted(-residual[heavy], -GRID, side="right")
    sampled_count = np.searchsorted(-shifted[tested], -GRID, side="right")
    light_n = np.zeros(values.shape[1])
    light_q = 0.
    last_heavy = last_sampled = 0
    for level, tau in enumerate(GRID):
        h, s = heavy_count[level], sampled_count[level]
        entering_heavy = heavy[last_heavy:h]
        entering_sample = tested[last_sampled:s]
        ds += residual[entering_heavy].sum()
        ns += residual[entering_heavy] @ values[entering_heavy]
        qs += residual[entering_heavy] @ squared[entering_heavy]
        light_n += values[entering_sample].sum(0) - values[entering_heavy].sum(0)
        light_q += squared[entering_sample].sum() - squared[entering_heavy].sum()
        last_heavy, last_sampled = h, s
        count = int(s - h)
        estimated_d = ds + tau * count
        dd = tau * chernoff(count)
        if ds <= 0 or estimated_d <= dd:
            continue
        c = ns / ds
        approximation = (ns + tau * light_n) / estimated_d
        rc = vmax + np.linalg.norm(c)
        g = tau * max(0., light_q - 2 * light_n @ c + count * (c @ c))
        b = tau * rc ** 2 * LG
        gplus = ((math.sqrt(2 * b) + math.sqrt(2 * b + 4 * (g + b / 3))) / 2) ** 2
        zeta = math.sqrt(2 * tau * gplus * L) + 2 / 3 * tau * rc * L
        beta = (zeta + np.linalg.norm(approximation - c) * dd) / (estimated_d - dd)
        b = tau * vmax ** 2 * LG
        qminus = ((math.sqrt(2 * b + 4 * max(0., tau * light_q - b / 3)) - math.sqrt(2 * b)) / 2) ** 2
        mlo = math.sqrt((qs + qminus) / (estimated_d + dd))
        if beta <= .05 * mlo:
            direct = np.zeros_like(weights)
            sample = residual >= tau * uniforms
            assert sample.sum() == s
            direct[:m] = base + np.where(sample, np.maximum(tau, residual), 0.)
            direct[m:] = weights[m:]
            assert np.linalg.norm(approximation - (direct @ values / direct.sum())) <= 1e-11 * rms
            return level, float(np.linalg.norm(approximation - truth) / rms)
    return None, 0.


def price(logw, values, squared, u, width, anchor):
    pool = len(u)
    weights = np.exp(logw)
    log_base = np.minimum(logw[:, :pool], floors(logw[:, :pool], width, anchor))
    base = np.minimum(weights[:, :pool], np.exp(log_base))
    levels, error = zip(*(residual_stop(w, b, values, squared, u) for w, b in zip(weights, base)))
    if any(level is None for level in levels):
        return {"fallback": True, "levels": levels}
    residual = weights[:, :pool] - base
    taus = np.array([GRID[level] if level >= 0 else np.inf for level in levels])
    sample = (residual >= taus[:, None] * u).any(axis=0)
    upper = residual.reshape(6, -1, width).max(axis=2)
    possible = (upper[:, :, None] >= taus[:, None, None] * u.reshape(-1, width)).any(axis=0).ravel()
    assert np.all(~sample | possible)
    # Optimistic logical bytes. Score caps, anchoring scans and error metadata are granted.
    summary_bytes = (520 if anchor is None else 6 * 528) * (pool // width)
    row_bytes = 256 * (int(sample.sum()) + int(possible.sum())) + 512 * (len(values) - pool)
    return {"fallback": False, "levels": levels, "worst_error": max(error),
            "sample_rows": int(sample.sum()), "potential_rows": int(possible.sum()),
            "row_bytes": row_bytes, "value_summary_bytes": summary_bytes}


def replay(captures, manifest, baseline):
    variants = ((32, "constant"), (128, "constant"), (32, "anchor"), (128, "anchor"))
    for pidx, prompt in enumerate(manifest["prompts"]):
        for name, expected_hash in prompt["layer_file_sha256"].items():
            layer = int(Path(name).stem.split("_")[-1])
            path = captures / prompt["id"] / name
            assert hashlib.sha256(path.read_bytes()).hexdigest() == expected_hash
            with np.load(path, allow_pickle=False) as operands:
                q, k, v, positions = (operands[key] for key in ("q", "k", "v", "query_positions"))
            for group in range(2):
                keys = decode(k[:, group])
                values = decode(v[:, group])
                squares = np.einsum("ij,ij->i", values, values)
                permutations = {}
                for offset in manifest["primary_offsets"]:
                    position = int(positions[offset])
                    old = baseline[prompt["id"], layer, group, position]
                    n, pool = old["n"], old["pool"]
                    if pool not in permutations:
                        spatial = leaves(keys[:pool], spatial=True)[0]
                        permutations[pool] = np.r_[spatial, np.arange(pool, len(keys))]
                    heads = slice(group * 6, (group + 1) * 6)
                    dot = decode(q[offset, heads]) @ keys[:n].T / math.sqrt(128)
                    logw = dot - dot.max(axis=1, keepdims=True)
                    rng = np.random.default_rng(np.random.SeedSequence([7, pidx, layer, group, position]))
                    u = 1 - rng.random(pool)
                    assert int((np.exp(logw[:, :pool]) >= GRID[old["levels"], None] * u).any(0).sum()) == old["sampled_rows"]
                    profile = None
                    if offset > 0:
                        prev = decode(q[offset - 1, heads]) @ keys[:pool].T / math.sqrt(128)
                        profile = prev - prev.max(axis=1, keepdims=True)
                    order = permutations[pool][:n]
                    result = {}
                    for width, mode in variants:
                        if mode == "anchor" and profile is None:
                            continue
                        anchor = profile[:, order[:pool]] if mode == "anchor" else None
                        result[f"{width}-{mode}"] = price(
                            logw[:, order], values[order], squares[order], u[order[:pool]],
                            width, anchor,
                        )
                    yield {"prompt": prompt["id"], "workload": prompt["workload"], "layer": layer,
                           "group": group, "position": position, "n": n, "pool": pool,
                           "reference_rows": old["sampled_rows"], "methods": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("captures", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    manifest_bytes = args.manifest.read_bytes()
    archive = json.loads(gzip.decompress(args.receipt.read_bytes()))
    assert archive["manifest_sha256"] == hashlib.sha256(manifest_bytes).hexdigest()
    baseline = {(r["prompt"], r["layer"], r["group"], r["position"]): r
                for r in archive["rows"] if r["epsilon"] == .05}
    rows = list(replay(args.captures, json.loads(manifest_bytes), baseline))
    assert len(rows) == len(baseline)
    args.output.write_text(json.dumps({"rows": rows}, indent=2) + "\n")


if __name__ == "__main__":
    main()
