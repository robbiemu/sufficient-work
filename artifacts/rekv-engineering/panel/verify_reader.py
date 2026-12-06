"""Exercise the native-sealed reader and fail-closed host API on development cases."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import torch

from cases import cases

ENGINE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ENGINE))
sys.path.insert(0, str(ENGINE.parents[1] / "scripts"))
sys.path.insert(0, str(ENGINE.parents[0] / "rekv-solve/spark/integer"))
sys.path.insert(0, str(ENGINE.parents[0] / "rekv-solve/spark"))

import integer_oracle as oracle
from panel_oracle import audit


def check(group, reference):
    y = group.read()
    words = y.view(torch.int16).cpu().numpy().view(np.uint16).copy()
    # The relative audit reports zero when the value norm is zero.
    if not np.any(reference.v & 0x7fff) and np.any(words & 0x7fff):
        raise ArithmeticError("nonzero output on an all-zero value cache")
    enclosure = audit(reference)({"output": oracle.common.widen(words)})["output"]
    pressure = group.pressure.cpu().numpy()
    if not np.all(enclosure <= pressure) or not np.all(enclosure <= oracle.PASS):
        raise ArithmeticError("fresh native-sealed output differs from its directed guarantee")
    return words, enclosure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--seal-lib", type=Path, required=True)
    parser.add_argument("--dense-lib", type=Path)
    parser.add_argument("--all", action="store_true", help="check both offsets in every capture group")
    args = parser.parse_args()

    from reader import CertifiedGroup

    seen = set()
    checked_recovery = False
    with torch.inference_mode():
        for case in cases(args.capture, args.manifest, offsets=None if args.all else (0,)):
            key = case.workload, case.layer
            if not args.all and key in seen:
                continue
            seen.add(key)
            reference = oracle.Capture(case.source, 10, case.operands())
            group = CertifiedGroup(case.q, case.k, case.v, sealed_rows=case.sealed,
                                   seal_library=args.seal_lib, dense_library=args.dense_lib)
            if not group.compact:
                raise ArithmeticError("native seal unexpectedly sent a natural case to exact-only")
            words, error = check(group, reference)
            print(json.dumps({**case.provenance(), "route": "native_sealed",
                              "output_sha256": sha256(words.tobytes()).hexdigest(),
                              "pressure": group.pressure.tolist(),
                              "directed_error_upper": error.tolist()}), flush=True)
            if not checked_recovery:
                dense = CertifiedGroup(case.q, case.k, case.v, dense_library=args.dense_lib)
                _, dense_error = check(dense, reference)
                print(json.dumps({"route": "exact_only", "directed_error_upper": dense_error.tolist()}),
                      flush=True)
                q = group.query.clone()
                group.query[0, 0] = float("nan")
                try:
                    group.read()
                except ArithmeticError:
                    pass
                else:
                    raise ArithmeticError("nonfinite query escaped the certified host read")
                group.query.copy_(q)
                recovered, _ = check(group, reference)
                if not np.array_equal(recovered, words):
                    raise ArithmeticError("certificate did not recover after a valid query")
                checked_recovery = True
                print(json.dumps({"nonfinite_query_rejected": True, "valid_query_recovered": True}), flush=True)


if __name__ == "__main__":
    main()
