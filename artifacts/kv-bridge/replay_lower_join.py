#!/usr/bin/env python3
"""Fuse paid light-score lower endpoints with the exact sampled-row stream."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from kv_cert_intervals import down, exp_bounds, scores, up
from lower_stop import predict
from replay_join import CHUNK, RowCodes, light_need_exact, read_operands, sha, snapshot, write_gzip
from replay_stop import GRID, li


METHODS = ("interval", "first_hit", "first_hit_plus_paid")
FULL_GRID = tuple(range(len(GRID)))


def case(q, keys, values, nv, m, draws, cap, reference):
    n = len(values)
    end = m // CHUNK * CHUNK
    assert len(draws) == m
    exact_score = q @ keys[:n].T / math.sqrt(q.shape[1])
    exact_weight = np.exp(exact_score - exact_score.max(axis=1)[:, None])
    raw_lo, raw_hi = scores(q, keys[:n])
    pivot_lo, pivot_hi = raw_lo.max(1), raw_hi.max(1)
    score_lo, score_hi = cap.score_intervals(q)
    pivot_need = (score_hi >= pivot_lo[:, None]).any(0)
    lo, hi = exp_bounds(down(score_lo - pivot_hi[:, None]), up(score_hi - pivot_lo[:, None]))
    hi = np.minimum(1., hi)
    assert np.all(lo <= exact_weight[:, :end]) and np.all(exact_weight[:, :end] <= hi)

    # Read an ambiguous row no later than the first stage it could enter.
    # This lets us use its exact weight as soon as it is a light sample.
    # Pivots are resolved before sampling and can also be reused at every stage.
    possible_entry = np.searchsorted(-GRID, -up(hi / draws[:end]), side="left")
    clipped = np.minimum(possible_entry, len(GRID) - 1)
    ambiguous = (possible_entry < len(GRID)) & (lo < up(GRID[clipped] * draws[:end]))
    # On exact first entry e, membership gives w_i >= tau_e U_i.
    # This datum is available before the row contributes to light moments.
    first_hit = np.searchsorted(-GRID, -exact_weight[:, :end] / draws[:end], side="left")
    hit = np.where(first_hit < len(GRID), down(GRID[np.minimum(first_hit, len(GRID) - 1)]
                                              * draws[:end]), 0.)
    assert np.all(hit <= exact_weight[:, :end])
    paid = np.where(ambiguous | pivot_need, exact_weight[:, :end], np.maximum(lo, hit))
    metadata = {key: size * (end // CHUNK)
                for key, size in cap.append().items() if key != "streams"}
    truth = (exact_weight @ values) / exact_weight.sum(1)[:, None]
    rms = np.sqrt((exact_weight @ nv) / exact_weight.sum(1))
    results = {}
    for name, lower in zip(METHODS, (lo, hit, paid)):
        floors = np.concatenate((lower, exact_weight[:, end:m]), axis=1)
        stops = [predict(w, values, nv, m, draws, floor) for w, floor in zip(exact_weight, floors)]
        fallback = any(s is None for s in stops)
        stages = np.asarray([s if s is not None else len(GRID) - 1 for s in stops])
        if not fallback:
            assert np.all(np.asarray(reference["bennett"]["levels"]) <= stages)
            assert np.all(stages <= np.asarray(reference["bennett_blind"]["levels"]))
            if name == "first_hit_plus_paid":
                assert np.all(stages <= results["interval"]["levels"])
                assert np.all(stages <= results["first_hit"]["levels"])
        tau = GRID[stages]
        per_head = exact_weight[:, :m] >= (tau[:, None] * draws)
        sample = per_head.any(axis=0)
        candidates = light_need_exact(lo, hi, draws[:end], stages, FULL_GRID)
        checked = snapshot(np.arange(end), candidates, pivot_need, sample, n, m, metadata, fallback)
        if name == "first_hit_plus_paid":
            # Validate enough keys are charged to source every reused exact
            # lower weight ever consumed while it was a light sample.
            read = candidates | pivot_need
            used = per_head[:, :end] & (possible_entry <= stages[:, None]) & ambiguous
            assert np.all(read | ~used.any(axis=0))
        weighted = np.where(per_head, np.maximum(exact_weight[:, :m], tau[:, None]), 0.)
        estimate = (weighted @ values[:m] + exact_weight[:, m:] @ values[m:]) / (
            weighted.sum(1) + exact_weight[:, m:].sum(1))[:, None]
        # A head with no certified level returns the full dense result.
        fallback_heads = np.asarray([s is None for s in stops])
        estimate[fallback_heads] = truth[fallback_heads]
        errors = np.divide(np.linalg.norm(estimate - truth, axis=1), rms,
                           out=np.zeros_like(rms), where=rms > 0)
        results[name] = dict(levels=stops, fallback=fallback, pool_samples=int(sample.sum()),
                             observed_max_error=float(errors.max()), ledger=checked)
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "stops", "output"):
        ap.add_argument(name, type=Path)
    args = ap.parse_args()
    manifest = json.loads(args.manifest.read_bytes())
    assert sha(args.manifest) == "dc42f933d03bc98b079a2dc893b69e333a1761838c9452f58ad5e3487493339b"
    reference = json.loads(args.stops.read_bytes())
    assert reference["manifest_sha256"] == sha(args.manifest)
    old = {(r["prompt"], r["layer"], r["group"], r["position"]): r["methods"]
           for r in reference["rows"]}
    rows = []
    for pidx, prompt in enumerate(manifest["prompts"]):
        for filename, digest in prompt["layer_file_sha256"].items():
            layer = int(Path(filename).stem.split("_")[-1])
            qq, kk, vv = read_operands(args.captures, prompt, filename, digest)
            for group in range(2):
                keys, values = li.decode(kk[:, group]), li.decode(vv[:, group])
                norm_squared = np.einsum("ij,ij->i", values, values)
                last_end = None
                for offset in manifest["primary_offsets"]:
                    position = prompt["query_positions"][offset]
                    n = position + 1
                    m = (n - 64) // 128 * 128
                    end = m // CHUNK * CHUNK
                    if end != last_end:
                        cap = RowCodes.encode(keys[:end], "lloyd", 4)
                        last_end = end
                    q = li.decode(qq[offset, group * 6:group * 6 + 6])
                    rng = np.random.default_rng(np.random.SeedSequence([7, pidx, layer, group, position]))
                    draws = 1. - rng.random(m)
                    previous = old[(prompt["id"], layer, group, position)]
                    arms = case(q, keys, values[:n], norm_squared[:n], m, draws, cap, previous)
                    rows.append(dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer,
                                     group=group, position=position, n=n, m=m, arms=arms))
        print(f"{prompt['id']} complete", flush=True)
    assert len(rows) == len(old) == 256
    summary = {}
    for workload in ("pg19", "ruler"):
        selected = [r for r in rows if r["workload"] == workload]
        arms = {}
        for name in METHODS:
            readings = [r["arms"][name] for r in selected]
            p95 = lambda xs: sorted(xs)[(95 * len(readings) - 1) // 100]
            arms[name] = dict(
                p95_samples=p95(x["pool_samples"] for x in readings),
                p95_row_key_fraction=p95(x["ledger"]["key_aligned_128_bytes"] / (256 * r["n"])
                                         for r, x in zip(selected, readings)),
                p95_tile_key_fraction=p95(x["ledger"]["key_whole_128row_tile_bytes"] / (256 * r["n"])
                                          for r, x in zip(selected, readings)),
                fallbacks=sum(x["fallback"] for x in readings),
                worst_error=max(x["observed_max_error"] for x in readings),
                max_value_only=max(x["ledger"]["final_sampled_rows_value_only"] for x in readings),
                below_modeled_overhead=sum(x["ledger"]["falls_below_modeled_scan_excess"] for x in readings))
        summary[workload] = arms
    write_gzip(args.output, dict(sha256=dict(manifest=sha(args.manifest), stops=sha(args.stops),
                                            script=sha(Path(__file__))),
                                 summary=summary, rows=rows))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
