#!/usr/bin/env python3
"""Export actual bounded CPU actions and independently computed checkpoints."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


def words_bf16(values):
    return ((np.asarray(values, dtype=np.float32).view(np.uint32)) >> 16).astype(np.uint16)


def load_capture(path):
    with np.load(path, allow_pickle=False) as source:
        q, k, v = [(source[name].astype(np.uint32) << 16).view(np.float32).astype(float)
                   for name in ("q", "k", "v")]
        sealed = int(source["sealed"])
    return q, k, v, sealed


def checkpoint_tuple(st):
    z, n, au, bu, ee, du = st
    stored = np.concatenate((z[:, None], n), axis=1).astype("<f4")
    side = np.stack((au, bu, ee, du)).astype("<f8").reshape(-1).view("<u4")
    return stored, side


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", action="append")
    parser.add_argument("--bits", default="84")
    parser.add_argument("--block", type=int, default=8)
    args = parser.parse_args()
    root = args.project / "artifacts" / "rekv-solve"
    sys.path[:0] = [str(root / "split"), str(args.project / "scripts"), str(root / "joint")]
    import compact_state as split
    from kv_cert_reference import dense_reference_bounds
    split.SHORT = "trio"
    kb, vb = map(int, args.bits)
    modes = args.mode or ["lpalastn1", "lpvlastn1", "lpsn1~50", "lpvn4"]
    args.output.mkdir(parents=True, exist_ok=True)
    plan_listing = {"codec": [kb, vb], "block": args.block, "modes": modes,
                    "operation_probes": ["probe_k_then_v", "probe_v_then_k"], "rows": []}
    for path in sorted(args.inputs.glob("*.npz")):
        q, k, v, sealed = load_capture(path)
        header = split.J.seal(k, v, sealed, kb, vb)
        data = split.prep(q, k, v, sealed, header, kb, vb, retain=False)
        target = None
        P, _, maximum, base, *_ = data
        initial_state, initial_aux = checkpoint_tuple(base)
        p_name = args.output / f"{path.stem}.plan.npz"
        pivot = split.scores(q, k[P*32:])[1].max(axis=1)
        initial_y = split.issue(base, data[1], maximum)[0]
        geometry = np.zeros((P, 16), dtype=np.float64)
        geometry[:, 0] = header[4]
        geometry[:, 1] = header[5]
        output_records = {
            "geometry": geometry,
            "initial_checkpoint": initial_state,
            "initial_aux_words": initial_aux,
            "initial_output_bf16": words_bf16(initial_y),
            "pivot": pivot,
        }

        def complete():
            nonlocal target
            if target is None:
                target = dense_reference_bounds(q, k, v)
            return split.checked_dense(target)

        listing = {"file": path.name, "input_sha256": sha256(path.read_bytes()).hexdigest(),
                   "rows": len(k), "sealed": sealed, "packed_pages": P, "roles": {}}
        for mode in modes:
            checkpoint_data = []
            calls = []
            late_values = []
            open_cpu = data[7]

            def wrapped(ids, old, new, st):
                result, kids, ce = open_cpu(ids, old, new, st)
                z, n, au, bu, ee, du = result
                z, n, ee, wide = split.compact_checkpoint(z, n, ee, maximum)
                checkpoint_data.append(checkpoint_tuple((z, n, au, bu, ee, du)))
                calls.append(np.stack((ids, old, new), 1).astype(np.int32))
                coeff_rows = np.zeros((args.block, 6), dtype=np.float64)
                for kid, col in zip(kids, ce.T):
                    coeff_rows[np.flatnonzero(ids == kid)[0]] = col
                late_values.append(coeff_rows)
                if wide:
                    raise ArithmeticError("GPU compact replay requires finite narrow checkpoints")
                return result, kids, ce

            run_data = tuple(wrapped if i == 7 else x for i, x in enumerate(data))
            rec, y = split.run(run_data, {"dense": len(k) * 512}, kb, vb, False, mode,
                               args.block, trace=True, complete=complete)
            rows = np.full((len(calls), args.block, 3), -1, dtype=np.int32)
            for block, call in zip(rows, calls):
                block[:len(call)] = call
            logical_actions = 0
            for group, record in zip(calls, rec.pop("history")):
                logical_actions += len(group)
                if group[:, 0].tolist() != record["ids"] or (group[:, 2] ^ group[:, 1]).tolist() != record["act"]:
                    raise ArithmeticError("intercepted schedule differs from CPU trace")
            values, side = map(np.stack, zip(*checkpoint_data)) if checkpoint_data else (
                np.empty((0, 6, 129), "<f4"), np.empty((0, 48), "<u4"))
            output_records.update({mode + "_actions": rows,
                                   mode + "_checkpoints": values,
                                   mode + "_aux_words": side,
                                   mode + "_late_value": np.stack(late_values) if late_values else
                                   np.empty((0, args.block, 6), np.float64),
                                   mode + "_output_bf16": words_bf16(y)})
            listing["roles"][mode] = {**rec, "logical_actions": logical_actions}
        adaptive = output_records[modes[0] + "_actions"]
        key_only = adaptive[(adaptive[:, :, 1] == 0) & (adaptive[:, :, 2] == 1)]
        sample = int(key_only[0, 0]) if len(key_only) else 0
        probes = {"probe_k_then_v": (1, (10880, 16384)), "probe_v_then_k": (2, (12800, 16384))}
        for name, (partial, logical_bytes) in probes.items():
            st = base
            actions = np.full((2, args.block, 3), -1, np.int32)
            actions[:, 0] = [[sample, 0, partial], [sample, partial, 3]]
            expected = []
            sides = []
            late_values = []
            for pid, old, new in actions[:, 0]:
                st, _, ce = data[7](np.array([pid]), np.array([old]), np.array([new]), st)
                coeff_rows = np.zeros((args.block, 6), dtype=np.float64)
                if ce.size:
                    coeff_rows[0] = ce[:, 0]
                late_values.append(coeff_rows)
                z, n, au, bu, ee, du = st
                z, n, ee, wide = split.compact_checkpoint(z, n, ee, maximum)
                if wide:
                    raise ArithmeticError("operation probe requires a compact checkpoint")
                st = (z, n, au, bu, ee, du)
                image, side = checkpoint_tuple(st)
                expected.append(image)
                sides.append(side)
            y, _, pressure, _ = split.issue(st, data[1], maximum)
            output_records.update({name + "_actions": actions,
                                   name + "_checkpoints": np.stack(expected),
                                   name + "_aux_words": np.stack(sides),
                                   name + "_late_value": np.stack(late_values),
                                   name + "_output_bf16": words_bf16(y)})
            listing["roles"][name] = {
                "operation_probe": True,
                "probe_page": sample,
                "steps": 2,
                "logical_actions": 2,
                "traffic": sum(logical_bytes) if [kb, vb] == [8, 4] else None,
                "bound": float(pressure.max()),
                "checked_dense_fallback": False,
            }
        np.savez(p_name, **output_records)
        listing["plan_sha256"] = sha256(p_name.read_bytes()).hexdigest()
        plan_listing["rows"].append(listing)
        print(path.name, {m: (r.get("counts", []), r["steps"]) for m, r in listing["roles"].items()}, flush=True)
    (args.output / "manifest.json").write_text(json.dumps(plan_listing, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
