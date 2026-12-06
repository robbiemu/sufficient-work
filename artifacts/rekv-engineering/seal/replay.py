"""Compare K10/V6 seals on the pinned sixth development captures."""

import argparse
from copy import copy
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from native import NativeSealer
from seal import MODES, merge_scales, seal_tiles


HERE = Path(__file__).resolve().parent
ARTIFACTS = HERE.parents[1]
for path in (
    HERE.parent / "panel", ARTIFACTS / "rekv-solve/spark/integer",
    ARTIFACTS / "rekv-solve/spark", ARTIFACTS.parent / "scripts",
):
    sys.path.insert(0, str(path))

from cases import cases
import integer_oracle as oracle
from panel_oracle import audit


MANIFEST = "460f30a4c6c5bb6230a3010159fb5f980506dc77def9b96b7abc117530461a76"


def replace_seals(reference, seals):
    """Use the candidate prefix and keep the reference's exact suffix."""
    a = copy(reference)
    for name in ("km", "ks", "vm", "vs", "key_high", "shared"):
        setattr(a, name, getattr(seals, name))
    a.metadata = np.concatenate((seals.metadata, reference.metadata[:, a.pages:]), axis=1)
    raw_lower = float(oracle.common.lower32(oracle.norm_bounds(a.v64[a.end:])[0].max(initial=0.)))
    raw_upper = float(a.metadata[2, a.pages:].max(initial=0.))
    a.uscale, a.vscale, a.tol = merge_scales(seals, raw_lower, raw_upper)
    return a


def check_path(a, budget, ordering):
    partials, forecast = oracle.initial(a, check=False)
    state = oracle.summary(a, partials)
    initial = state[1].copy()
    selected = []
    fixed = oracle.priority(a, partials, state, "frozen", forecast)
    for _ in range(min(budget, a.sealed_tiles)):
        if np.all(state[1] <= oracle.PASS):
            break
        if ordering == "initial":
            rank = fixed.copy()
        else:
            rank = oracle.priority(a, partials, state, "feedback", forecast)
        rank[selected] = -np.inf
        tile = int(rank.argmax())
        selected.append(tile)
        restore = oracle.raw(a, tile)
        for destination, source in zip(partials, restore):
            destination[:, tile] = source
        state = oracle.summary(a, partials)
    return initial, selected, state[1], state[0]


def finite(x):
    return [float(v) if np.isfinite(v) and v < 1.e30 else None for v in x]


def run(case, budget, ordering, audit_outputs, modes=MODES, native=None):
    reference = oracle.Capture(case.source, 10, case.operands())
    k, v = [x[:reference.end].reshape(-1, 128, 128) for x in (case.k, case.v)]
    arms = {"gram_four": reference}
    for mode in modes:
        arms[mode] = replace_seals(reference, seal_tiles(k, v, mode))
    if native is not None:
        arms["native_four"] = replace_seals(reference, native(k, v))
    outcomes = {mode: check_path(a, budget, ordering) for mode, a in arms.items()}
    errors = audit(reference)({mode: out[3] for mode, out in outcomes.items()}) if audit_outputs else None
    result = {}
    for mode, (initial, selected, pressure, output) in outcomes.items():
        passed = pressure <= oracle.PASS
        row = {
            "initial_passed_heads": int(np.count_nonzero(initial <= oracle.PASS)),
            "final_passed_heads": int(np.count_nonzero(passed)),
            "initial_pressure": finite(initial), "final_pressure": finite(pressure),
            "selected_tiles": selected,
            "output_sha256_le_u16": sha256(oracle.common.bf16_words(output).astype("<u2").tobytes()).hexdigest(),
            "header_word_changes": sum(np.count_nonzero(getattr(reference, field) != getattr(arms[mode], field))
                                       for field in ("km", "ks", "vm", "vs")),
            "packed_byte_changes": sum(np.count_nonzero(getattr(reference, field) != getattr(arms[mode], field))
                                       for field in ("key_high", "shared")),
        }
        if errors is not None:
            error = errors[mode]
            if np.any(error[passed] > pressure[passed]):
                raise ArithmeticError(f"{case.provenance()}: directed audit failed for {mode}")
            row["directed_error"] = error.tolist()
        result[mode] = row
    return {**case.provenance(), "arms": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--offsets", type=int, nargs="+", default=[0, 36])
    parser.add_argument("--budget", type=int, default=4)
    parser.add_argument("--ordering", choices=("initial", "refresh"), default="initial")
    parser.add_argument("--modes", choices=MODES, nargs="+", default=MODES)
    parser.add_argument("--native", type=Path, help="also replay the native seal from this library")
    parser.add_argument("--limit", type=int, help="maximum number of selected cases")
    parser.add_argument("--layer", type=int, choices=(0, 27))
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if not 0 <= args.budget <= 32 or (args.limit is not None and args.limit < 1):
        parser.error("invalid restoration budget or case limit")
    print(json.dumps({"run": {"manifest": MANIFEST, "budget": args.budget, "offsets": args.offsets,
                              "ordering": args.ordering, "directed_audit": args.audit,
                              "modes": args.modes, "native": args.native is not None}}), flush=True)
    native = NativeSealer(args.native) if args.native else None
    count = 0
    for case in cases(args.capture, MANIFEST, args.offsets):
        if args.layer is not None and case.layer != args.layer:
            continue
        result = run(case, args.budget, args.ordering, args.audit, args.modes, native)
        print(json.dumps(result, allow_nan=False), flush=True)
        count += 1
        if count == args.limit:
            break


if __name__ == "__main__":
    main()
