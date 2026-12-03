#!/usr/bin/env python3
"""Compare always-A4 and always-A8 with one shared folded W4 matrix."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path
import platform
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
SOURCE_COMMIT = "098893e5212ff1116e93258eebf5eea21522230e"
FIXTURE_SHA256 = "6195778e6a24a5593336870cbf2615d84060a97343c0b44c2e082daba68eb5cf"
ESCAPE_REPORT_SHA256 = "8b4b70d7bc2d352ab88569ed185274e8b7f6d3b9c6121aac3a0af518c814df0e"
POLICY = "artifacts/hadamard_qwen_a4_policy.json"
SOURCE_SHA256 = {
    POLICY: "50cf2ec8fc43b81e07ce375645592bc51439ca162196000ed983f0b48fd9c969",
    "scripts/capture_hadamard_corpus.py": "81dd5c29d8d3f53644c466d9419f049d05d74a5648a35c519bebbd7d451e6133",
    "scripts/capture_hadamard_layers.py": "e739aa16379965f46e3e893864b6a56c273ef421dd81bb5c415089c248a7aaf0",
    "scripts/replay_hadamard_a4_escape.py": "4c69ab5adc76ec3bf1b0603da0675bff40ad893c9cae8c537519e641f644dd7d",
    "scripts/replay_hadamard_layers.py": "7cb09ad683c73f9b29f8bc17e55a9c3ac2bdde9dc5ecb12347d30365ad7ba043",
    "scripts/replay_hadamard_output_guard.py": "5da7a90f99b3d65b47ca490d5cf26e3ef5c1a85286e0cb28947a64e774460a2c",
    "scripts/replay_hadamard_practical.py": "cf21aef3e71de4452317c9971aafb6831ee69e0d79b37f214351a6a1147f0a36",
    "scripts/replay_hadamard_signs.py": "c5795f0e984285a640296b70e34cc153f383b7d504b85f736572c8381e230fd5",
    "scripts/replay_hadamard_weight_stress.py": "e0bdf1db279828b0dad7477bf5e1859d056ad342910f76ae02b6837d0701efa0",
}
# Exact stored caps and A8 counts from rank1.cal_q95 in the old report.
FROZEN = {
    "model.layers.12.self_attn.o_proj": (0.04493112570891977, 80),
    "model.layers.12.mlp.down_proj": (0.11387209848764802, 142),
    "model.layers.4.self_attn.o_proj": (0.04101118947203149, 153),
    "model.layers.4.mlp.down_proj": (0.06993783274577194, 115),
}
RAYLEIGH_STEPS = 16


def sha256(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def verify(path, expected):
    observed = sha256(path)
    if observed != expected:
        raise ValueError(f"{path}: expected SHA-256 {expected}, got {observed}")


def verify_old_report(path):
    verify(path, ESCAPE_REPORT_SHA256)
    report = json.loads(path.read_text())
    for name, frozen in FROZEN.items():
        result = report["projections"][name]["rank1"]["cal_q95"]
        a8_rows = sum(result[domain]["a8_rows"] for domain in ("prose", "code"))
        if (result["tau"], a8_rows) != frozen:
            raise ValueError(f"{name}: old route count or threshold changed")


def weight_gain_sample(difference):
    """Sample the squared weight-error gain with a deterministic vector."""
    direction = np.ones(difference.shape[0], dtype=np.float64)
    transpose = difference.T
    for _ in range(RAYLEIGH_STEPS):
        direction = difference @ (transpose @ direction)
        direction /= np.linalg.norm(direction)
    image = transpose @ direction
    return float((image @ image) / (direction @ direction))


def error_metrics(error, input_energy, cap):
    squared_error = np.einsum("ij,ij->i", error, error)
    ratio = squared_error / input_energy
    return {
        "maximum_sse_per_input_energy": float(np.max(ratio)),
        "pooled_sse_per_input_energy": float(squared_error.sum() / input_energy.sum()),
        "rows_above_frozen_cap": int(np.count_nonzero(ratio > cap)),
    }


def evaluate(rows, weights, policy, name, pack):
    cap, old_a8_rows = FROZEN[name]
    signs = np.asarray(policy["signs"], dtype=np.int8)
    full_weights, rotated_weights, weight_peaks = pack.prepared_groups(weights, signs)
    w4, _ = pack.quantized_groups(rotated_weights, weight_peaks, 1.0)
    w4 = w4.reshape(weights.shape)
    weight_difference = w4 - full_weights.reshape(weights.shape)

    full, rotated, peaks = pack.prepared_groups(rows, signs)
    input_energy = np.einsum("ij,ij->i", rows, rows, dtype=np.float64)
    weight_error = full.reshape(rows.shape) @ weight_difference.T
    result = {
        "input_width": rows.shape[1],
        "output_width": weights.shape[0],
        "held_out_rows": len(rows),
        "frozen_tau": cap,
        "old_full_weight_certificate_a8_rows": old_a8_rows,
        "a4_clip_ratio": policy["alpha"],
        "weight_error_squared_gain_sample": weight_gain_sample(weight_difference),
        "w4_weight_only_against_full_weight": error_metrics(weight_error, input_energy, cap),
        "unconditional": {},
    }
    arms = (("A4", pack.Q, policy["alpha"]), ("A8", 127, 1.0))
    for label, levels, clip in arms:
        grid, _ = pack.quantized_groups(rotated, peaks, clip, levels=levels)
        activation_error = (grid - full).reshape(rows.shape) @ w4.T
        result["unconditional"][label] = {
            "activation_only_against_same_w4": error_metrics(activation_error, input_energy, cap),
            "combined_against_full_weight": error_metrics(weight_error + activation_error, input_energy, cap),
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--escape-report", type=Path, help="Also verify the old cap and route-count source")
    parser.add_argument("--output", type=Path, help="Write the JSON receipt to this file")
    args = parser.parse_args()

    verify(args.fixture, FIXTURE_SHA256)
    for relative, expected in SOURCE_SHA256.items():
        verify(ROOT / relative, expected)
    if args.escape_report is not None:
        verify_old_report(args.escape_report)

    sys.path.insert(0, str(ROOT / "scripts"))
    import replay_hadamard_practical as pack

    policies = json.loads((ROOT / POLICY).read_text())["projections"]
    projections = {}
    with np.load(args.fixture, allow_pickle=False) as fixture:
        test = fixture["splits"] == "test"
        metadata = json.loads(str(fixture["metadata_json"]))
        for index, name in enumerate(fixture["projection_names"].tolist()):
            selection = policies[name]
            policy = selection["policies"][selection["deployed"]]
            rows = fixture[f"p{index}_x"][test]
            weights = fixture[f"p{index}_w"].astype(np.float64)
            projections[name] = evaluate(rows, weights, policy, name, pack)

    receipt = {
        "arithmetic": "FP64 BLAS diagnostic with stored FP32 quantization scales",
        "runtime": {
            "platform": platform.platform(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "blas": np.__config__.show(mode="dicts")["Build Dependencies"]["blas"]["name"],
        },
        "inputs": {
            "source_commit": SOURCE_COMMIT,
            "source_sha256": SOURCE_SHA256,
            "runner_sha256": sha256(Path(__file__)),
            "fixture_sha256": FIXTURE_SHA256,
            "old_escape_report_sha256": ESCAPE_REPORT_SHA256,
            "old_escape_report_verified": args.escape_report is not None,
            "checkpoint": {
                "model": metadata["model_id"],
                "revision": metadata["revision"],
                "files_sha256": metadata["checkpoint_sha256"],
            },
            "corpora": {
                domain: {key: fields[key] for key in ("url", "sha256")}
                for domain, fields in metadata["corpora"].items()
            },
            "capture_runtime": metadata["versions"],
        },
        "weight_and_activation_group_width": pack.WIDTH,
        "rayleigh_iteration_steps": RAYLEIGH_STEPS,
        "projections": projections,
    }
    payload = json.dumps(receipt, indent=2, allow_nan=False) + "\n"
    if args.output is None:
        print(payload, end="")
    else:
        args.output.write_text(payload)


if __name__ == "__main__":
    main()
