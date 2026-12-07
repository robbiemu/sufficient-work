#!/usr/bin/env python3
"""Continue the charged 2.5% mass reader until retained RMS pressure passes."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import norm_bounds
from replay_paired_mass import Call, PackedIndex, index_rows, li, read_operands, stats, write_gzip
from retained_rms import TOL, mask_from_receipt, retained_value, sha


CONTINUATION = (100, 200)
VALUE_BYTES = 256
NORM_READ = 128


def evaluate(call, opened, q, weights_keys, values, norm_lower, vmax):
    d, _, u, eta = call.evidence(opened)
    mask = np.r_[np.repeat(opened, 2), np.ones(len(values) - 2 * len(opened), dtype=bool)]
    if vmax == 0.:
        return np.zeros((len(q), values.shape[1])), np.zeros(len(q)), mask, d, u, eta
    output, pressure = retained_value(q, weights_keys[mask], values[mask], norm_lower[mask], vmax, eta)
    return output, pressure, mask, d, u, eta


def candidate(q, keys, values, v_lo, v_hi, compiled, row, draws, levels):
    n, m = row["n"], row["pool"]
    exact_values = values[:n]
    vmax = max(v_hi[m - 1], norm_bounds(exact_values[m:])[1].max())
    initial_suffix = compiled.reader.suffix
    call = Call(q, keys[m:n], compiled)
    initial = row["arms"]["40"]["joint"]
    opened = mask_from_receipt(initial, m, n)[:m:2]
    call.ensure(np.flatnonzero(opened))
    baseline_lines = int((opened & ~compiled.raw).sum())
    check = evaluate(call, opened, q, keys[:n], exact_values, v_lo[:n], vmax)
    assert np.array_equal(check[3], initial["D"])
    assert np.array_equal(check[4], initial["U"])
    one_in = 40
    turns = []
    first_pressure = float(max(check[1]))
    for next_one_in in CONTINUATION:
        if np.all(check[1] <= TOL):
            break
        one_in = next_one_in
        more, nturn = call.ordinary(opened, one_in)
        assert np.all(more | ~opened)
        opened = more
        check = evaluate(call, opened, q, keys[:n], exact_values, v_lo[:n], vmax)
        turns.append(nturn)
    exact_fallback = bool(np.any(check[1] > TOL))
    if exact_fallback:
        opened[:] = True
        call.ensure(np.flatnonzero(opened))
        check = evaluate(call, opened, q, keys[:n], exact_values, v_lo[:n], vmax)
        assert np.all(check[1] <= TOL)

    out, pressure, mask, _, _, eta = check
    lines = int((opened & ~compiled.raw).sum())
    assert np.array_equal(call.fetched, opened)
    paid = compiled.fixed + (n - m) * VALUE_BYTES + 128 * lines
    assert paid <= row["packed_bytes"]
    assert (compiled.reader.suffix - initial_suffix) == 128 * lines

    # Dense truth is needed only for this offline outcome check and for
    # auditing exactly how many additionally sampled values are read.
    score = q @ keys[:n].T / np.sqrt(q.shape[1])
    w = np.exp(score - score.max(1, keepdims=True))
    denom = w.sum(1)
    truth = w @ exact_values / denom[:, None]
    rms = np.sqrt((w @ np.einsum("ij,ij->i", exact_values, exact_values)) / denom)
    observed = np.divide(np.linalg.norm(truth - out, axis=1), rms, out=np.zeros_like(rms), where=rms > 0)
    assert np.all(observed <= pressure + 1.e-12)
    hits = (w[:, :m] >= li.GRID[np.asarray(levels), None] * draws).any(0)
    assert np.all((w[:, ~mask].sum(1) / denom) <= eta + 1.e-14)
    retained = int(mask.sum())
    extra_sampled = int((hits & ~mask[:m]).sum())
    return {"passes": True, "exact_fallback": exact_fallback, "reached_one_in": one_in,
            "batch_rounds": turns, "initial_pressure": first_pressure,
            "pressure": pressure.tolist(), "true_error": observed.tolist(), "ordinary_cap": eta.tolist(),
            "paid_key_bytes": paid, "retained_value_rows": retained, "extra_sampled_value_rows": extra_sampled,
            "joint_key_value_bytes": paid + VALUE_BYTES * (retained + extra_sampled) + NORM_READ,
            "extra_lines_for_rms": lines - baseline_lines}


def replay(args, base, stages):
    panel = json.loads(args.manifest.read_bytes())
    archive = index_rows(base)
    for pidx, p in enumerate(panel["prompts"]):
        for name, expected in p["layer_file_sha256"].items():
            layer = int(Path(name).stem.split("_")[-1])
            qq, kk, vv = read_operands(args.captures, p, name, expected)
            for group in range(2):
                keys, values = li.decode(kk[:, group]), li.decode(vv[:, group])
                vlo, vhi = norm_bounds(values)
                vhi = np.maximum.accumulate(vhi)
                cached = None
                for off in panel["primary_offsets"]:
                    pos = p["query_positions"][off]
                    key = (p["id"], layer, group, pos)
                    row = archive[key]
                    m = row["pool"]
                    if cached is None or cached.reader.n != m:
                        cached = PackedIndex(kk[:m, group])
                    rng = np.random.default_rng(np.random.SeedSequence([7, pidx, layer, group, pos]))
                    u = 1. - rng.random(m)
                    q = li.decode(qq[off, 6 * group:6 * group + 6])
                    stop = stages[key]["methods"]["first_entry"]
                    assert not stop["fallback"]
                    outcome = candidate(q, keys, values, vlo, vhi, cached, row, u, stop["levels"])
                    yield {key: row[key] for key in ("prompt", "workload", "layer", "group", "position", "n",
                                                     "pool", "packed_bytes")} | outcome
        print(p["id"], flush=True)


def summarize(rows):
    output = {}
    for workload in ("pg19", "ruler"):
        cells = [r for r in rows if r["workload"] == workload]
        output[workload] = {
            "calls": len(cells), "opened_no_more": sum(not r["batch_rounds"] for r in cells),
            "fallback": sum(r["exact_fallback"] for r in cells),
            "key_dense_share": stats(r["paid_key_bytes"] / (VALUE_BYTES * r["n"]) for r in cells),
            "key_packed_share": stats(r["paid_key_bytes"] / r["packed_bytes"] for r in cells),
            "joint_kv_dense_share": stats(r["joint_key_value_bytes"] / (512 * r["n"]) for r in cells),
            "joint_kv_packed_densev_share": stats(r["joint_key_value_bytes"] /
                (r["packed_bytes"] + VALUE_BYTES * r["n"] + NORM_READ) for r in cells),
            "extra_lines": stats(r["extra_lines_for_rms"] for r in cells),
            "max_rms_bound": max(max(r["pressure"]) for r in cells),
            "max_observed_rms_error": max(max(r["true_error"]) for r in cells),
        }
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "paired", "stops", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    with gzip.open(args.paired, "rt") as stream:
        base = json.load(stream)
    assert base["sha256"]["manifest"] == sha(args.manifest)
    with gzip.open(args.stops, "rt") as stream:
        stops = index_rows(json.load(stream))
    rows = list(replay(args, base, stops))
    assert len(rows) == len(stops) == 256
    summary = summarize(rows)
    print(json.dumps(summary, indent=2))
    receipts = {name: sha(getattr(args, name)) for name in ("manifest", "paired", "stops")}
    receipts["script"] = sha(Path(__file__))
    write_gzip(args.output, {"sha256": receipts, "summary": summary, "rows": rows})


if __name__ == "__main__":
    main()
