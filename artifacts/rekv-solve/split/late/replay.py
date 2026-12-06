"""Replay a prospective singleton read on the expanded ReKV panel."""
import argparse
import gzip
import hashlib
import inspect
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "scripts")]

import compact_state as compact
from guard import basis, qualify
from kv_cert_reference import dense_reference_bounds, reference_error_bounds

MODES = ("lpsn1~25:128", "lpsn1~50:128", "lpsn1~75:128", "lpvn4:128")
K_ONLY_BYTES = 10880
MANIFEST_SHA = "edbc9575d53c7d9a2960ac9c90010b26ff8b220b22699379a4770e3f2111793a"
CADENCE_SHA = "3cd65f1fcdd27a580598e43e3e2b20a9aa96e465102d3b0f3c305ae13c2e4b16"


def pinned(path, expected, compressed=False):
    contents = path.read_bytes()
    if compressed:
        contents = gzip.decompress(contents)
    if hashlib.sha256(contents).hexdigest() != expected:
        raise ValueError(f"digest mismatch for {path}")
    return contents


def make_candidates(current, residual_caps, candidates, tape):
    # This chooser receives only the current accumulator and public tape.
    mass, numerator, _, _, _, _ = current
    if not np.all(np.isfinite(mass)) or not np.all(np.isfinite(numerator)):
        return []
    V, U, caps = residual_caps
    dual = basis(current, U, V)
    offered = []
    for page in candidates:
        A, B, C = (coeff[:, page] for coeff in tape)
        pressure = qualify(current, U, V, caps, A, B, C, dual)
        offered.append({"page": int(page), "upper": pressure})
    return offered


def audit_batch(state, operands, caps, make_reference):
    ids, actions = state["ids"], state["act"]
    if state["plans"] <= 1 or not state["steps"] or len(ids) < 2:
        return None
    page_states = state["now"]
    pool = np.union1d(state["cand"], ids)
    pool = pool[page_states[pool] == 0]
    if not 0 < len(pool) <= 16:
        return None
    prices = state["bids"]
    operand_bytes = prices[np.where(page_states[ids] == 0, actions - 1, 2 + page_states[ids])]
    assert K_ONLY_BYTES == prices[0] <= operand_bytes[0]
    current = state["st"]
    tape = (state["A"], state["B"], state["C"])
    offered = make_candidates(current, (state["V"], state["U"], caps), pool, tape)
    qualified = [r for r in offered if r["upper"] is not None and r["upper"] <= .05 - 2.**-29]
    chosen = min(qualified, key=lambda r: (r["upper"], r["page"])) if qualified else None

    # Below this line the observer verifies choices using opened or hidden operands.
    def issue(pages, to_open):
        before = page_states[pages]
        after, _, _ = state["opened"](pages, before, before | to_open, current)
        mass, numerator, au, bu, error, weight = after
        mass, numerator, error, wide = compact.compact_checkpoint(
            mass, numerator, error, state["U"]
        )
        y, _, pressure, failed = compact.issue(
            (mass, numerator, au, bu, error, weight), state["V"], state["U"]
        )
        return y, float(pressure.max()), not bool(failed.any()), wide

    for offer in offered:
        _, pressure, passes, _ = issue(np.array([offer["page"]]), np.array([1]))
        offer.update(issued=pressure, passes=passes)
        if offer["upper"] is not None:
            assert pressure <= offer["upper"]
    prefixes = []
    for stop in range(1, len(ids) + 1):
        _, pressure, passes, wide = issue(ids[:stop], actions[:stop])
        prefixes.append({"bytes": int(operand_bytes[:stop].sum()), "issued": pressure,
                         "passes": passes, "wide": wide})
    last_k = next((j for j in reversed(range(len(ids))) if actions[j] == 1), None)
    permutation = None
    if last_k is not None:
        _, pressure, passes, wide = issue(ids[last_k:last_k+1], actions[last_k:last_k+1])
        permutation = {"page": int(ids[last_k]), "issued": pressure, "passes": passes,
                       "bytes": int(operand_bytes[last_k]), "wide": wide}

    error_upper = None
    if chosen is not None:
        y, pressure, passes, wide = issue(np.array([chosen["page"]]), np.array([1]))
        assert wide == 0 and passes and pressure == chosen["issued"]
        exact = make_reference(*operands)
        error_upper = float(reference_error_bounds(y, exact)[1].max())
        assert error_upper <= pressure
    return {
        "step": state["steps"],
        "prior_operand_bytes": int(prices @ state["counts"]),
        "pressure_before": float(state["pr"].max()),
        "batch": np.column_stack((ids, actions)).tolist(),
        "batch_operand_bytes": int(operand_bytes.sum()),
        "offers": offered,
        "chosen_k": None if chosen is None else chosen["page"],
        "decision_bytes": 128 * (2 * len(pool) + 3),
        "prefixes": prefixes,
        "last_k_first": permutation,
        "dense_error_upper": error_upper,
    }


def observed_reader(observer):
    # Keep the receipt-producing source pinned. Insert an offline observer at
    # the unique transition where the reader has selected the next batch.
    source = inspect.getsource(compact.run)
    marker = "        old=now[ids]\n"
    if source.count(marker) != 1:
        raise ValueError("compact action transition changed")
    source = source.replace(marker, "        observer(locals())\n" + marker)
    globals_with_observer = dict(vars(compact), observer=observer)
    exec(compile(source, inspect.getsourcefile(compact.run), "exec"), globals_with_observer)
    return globals_with_observer["run"]


def replay(panel, rows):
    output = []
    compact.SHORT = "trio"
    archives = {}
    operated = [i for i, row in enumerate(rows)
                if any(row["pol"][mode]["plans"] > 1 for mode in MODES)]
    for i in operated:
        row = rows[i]
        prompt, layer, group, pos = row["id"]
        path = panel / prompt / f"layer_{layer:02}.npz"
        if path not in archives:
            pinned(path, row["sha"])
            with np.load(path, allow_pickle=False) as archive:
                archives = {path: [compact.J.expand_bf16(archive[key]) for key in ("q", "k", "v")]}
        q_all, k_all, v_all = archives[path]
        q = q_all[i % 4, 6 * group:6 * (group + 1)]
        k, v = k_all[:pos+1, group], v_all[:pos+1, group]
        header = compact.J.seal(k, v, row["n"], 8, 4)
        data = compact.prep(q, k, v, row["n"], header, 8, 4, False)
        key_proxy, _, _, _, value_max, value_spectral, *_ = header
        key_max = max(np.abs(key_proxy).max(), np.abs(k[len(key_proxy)*32:]).max())
        assert np.abs(q).max() <= 128 and key_max <= 512
        caps = (value_max.max(), max(value_max.max(), value_spectral.max()))
        reference_cache = []

        def exact_reference(*inputs):
            if not reference_cache:
                reference_cache.append(dense_reference_bounds(*inputs))
            return reference_cache[0]

        for mode in MODES:
            observed = []

            def observer(state):
                finding = audit_batch(state, (q, k, v), caps, exact_reference)
                if finding is not None:
                    observed.append(finding)

            run = observed_reader(observer)
            name, width = mode.split(":")
            actual, _ = run(data, row, 8, 4, False, name, int(width))
            expected = row["pol"][mode]
            assert (actual["charged"], actual["ids"]) == (expected["charged"], expected["ids"])
            if observed:
                output.append({"row": i, "id": row["id"], "mode": mode,
                               "charged": actual["charged"], "offers": observed})
    return output, len(operated)


def summarize(rows, results):
    summary = {}
    for mode in MODES:
        fixed = sum(row["pol"][mode]["charged"] for row in rows)
        wrapper = fixed
        equal_prefix_saving = 0
        for result in results:
            if result["mode"] != mode:
                continue
            for trial in result["offers"]:
                wrapper += trial["decision_bytes"]
                equal_prefix_saving -= trial["decision_bytes"]
                if trial["chosen_k"] is not None:
                    prefix = next(p for p in trial["prefixes"] if p["passes"])
                    wrapper += K_ONLY_BYTES - trial["batch_operand_bytes"]
                    equal_prefix_saving += prefix["bytes"] - K_ONLY_BYTES
        summary[mode] = {"original_bytes": fixed, "wrapper_bytes": wrapper,
                         "saving_with_equal_prefix_truncation": equal_prefix_saving}
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("expanded_panel", type=Path)
    args = parser.parse_args()
    pinned(args.expanded_panel / "manifest.json", MANIFEST_SHA)
    raw = pinned(HERE.parent / "cadence-calibration.jsonl.gz", CADENCE_SHA, compressed=True)
    rows = [json.loads(line) for line in raw.splitlines()]
    results, replayed = replay(args.expanded_panel, rows)
    for row in results:
        print(json.dumps(row, allow_nan=False))
    print(json.dumps({"replayed": replayed, "panel": len(rows),
                      "summary": summarize(rows, results)}))


if __name__ == "__main__":
    main()
