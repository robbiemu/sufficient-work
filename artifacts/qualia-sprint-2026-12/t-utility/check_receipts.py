#!/usr/bin/env python3
"""Check the compact utility evidence without training a model or using a GPU."""

import argparse
import csv
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np


HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(name):
    return json.loads((HERE / name).read_text())


def digest(payload):
    return sha256(payload).hexdigest()


def verify_public_inputs(digits, uci, pins, evidence):
    def checked(name, payload):
        pin = pins[name]
        require(len(payload) == pin["bytes"] and digest(payload) == pin["sha256"], name)
        return payload

    original = checked("digits.csv.gz", digits.read_bytes())
    checked("optdigits.zip", uci.read_bytes())
    with ZipFile(uci) as archive:
        train = checked("optdigits.tra", archive.read("optdigits.tra"))
        test = checked("optdigits.tes", archive.read("optdigits.tes"))
    require(gzip.decompress(original) == test, "Digits identity changed")
    train_rows = [line.rsplit(b",", 1)[0] for line in train.splitlines()]
    test_rows = [line.rsplit(b",", 1)[0] for line in test.splitlines()]
    require(len(train_rows) == len(set(train_rows)) == evidence["rows"]["optdigits.tra"], "UCI train size or repeats")
    require(len(test_rows) == len(set(test_rows)) == evidence["rows"]["optdigits.tes"], "UCI test size or repeats")
    require(not set(train_rows).intersection(test_rows), "overlapping UCI pixel vectors")


def verify_study(name, study, rows):
    plan = study["frozen_plan"]
    seeds, widths, arms = (plan[field] for field in ("study_seeds", "widths", "arms"))
    expected = {(seed, width, arm) for seed in seeds for width in widths for arm in arms}
    outcomes = {}
    for row in rows:
        key = (int(row["seed"]), int(row["width"]), row["arm"])
        require(key in expected and key not in outcomes, f"unexpected arm receipt {name} {key}")
        require(int(row["updates"]) == plan["steps"], f"SGD updates {key}")
        require(int(row["processed_examples"]) == plan["steps"] * plan["minibatch"], f"example uses {key}")
        require(plan["minibatch"] <= int(row["unique_examples"]) <= plan["split_sizes"][2], f"distinct rows {key}")
        require(list(map(int, row["audited_updates"].split())) == plan["audit_steps"], f"audit steps {key}")
        nll = float(row["evaluation_nll"])
        require(math.isfinite(nll) and nll >= 0, f"evaluation NLL {key}")
        outcomes[key] = nll
    require(outcomes.keys() == expected, f"incomplete arm coverage for {name}")
    require(study["source_cell_receipt_sha256"].keys() == {f"{s}:{w}" for s in seeds for w in widths},
            f"incomplete source receipt manifest for {name}")

    rng = np.random.default_rng(plan["bootstrap_seed"])
    bootstrap = rng.integers(len(seeds), size=(plan["bootstrap_draws"], len(seeds)))
    for contrast, reported in zip(plan["contrasts"], study["reported_contrasts"], strict=True):
        require(all(reported[field] == value for field, value in contrast.items()), f"contrast labels for {name}")
        first, second = contrast["first"], contrast["second"]
        deltas = np.array([[outcomes[seed, width, first] - outcomes[seed, width, second]
                            for width in widths] for seed in seeds])
        paired = deltas.mean(axis=1)
        checks = {
            "width_average_mean": paired.mean(),
            "width_average_percentile_95": np.percentile(paired[bootstrap].mean(axis=1), [2.5, 97.5]),
            "width_average_wins": int((paired < 0).sum()),
            "width_means": deltas.mean(axis=0),
            "width_percentile_95": np.percentile(deltas[bootstrap].mean(axis=1), [2.5, 97.5], axis=0).T,
        }
        for field, value in checks.items():
            np.testing.assert_allclose(value, reported[field], atol=5e-14, rtol=0, err_msg=f"{name} {first} {second} {field}")
    print(f"{name} {len(seeds) * len(widths)} verified endpoint cells")


def verify_head_dot(public_commit):
    receipt = read_json("head-dot-receipt.json")
    plan = read_json("head-dot-plan.json")
    cpu = receipt["workspace_cpu"]
    device = receipt["first_a100_attempt"]
    recovery = receipt["recovery"]
    gate = cpu["gate"]
    require(receipt["public_source_commit"] == public_commit, "head-dot public checkout differs")
    plan_hash = digest((HERE / "head-dot-plan.json").read_bytes())
    require(plan_hash == receipt["frozen_plan_sha256"] == receipt["frozen_head_dot_source_sha256"]["plan.json"],
            "head-dot plan hash differs")
    require((cpu["status"], cpu["mode"], cpu["verified_status"]) == ("pass", "gate", "verified-cpu-gate"),
            "head-dot Workspace CPU status")
    ties = {arm: {"cutoff_tie_ids": [5, 13], "zero_direction_ids": [3, 5]} for arm in ("full_dot", "head_dot")}
    require(gate["development_seed"] == plan["development_seed"] and gate["tie_controls"] == ties and
            gate["development_width_sha256"].keys() == set(map(str, plan["widths"])), "head-dot CPU ties or widths")
    require(device["worker_exit"] == 134 and device["last_worker_marker"] == "HEAD_DOT_TIES_START device=cuda:0",
            "head-dot A100 startup boundary")
    require(digest(f"{device['last_worker_marker']}\n".encode()) == device["worker_log_sha256"] and
            digest(f"{device['worker_exit']}\n".encode()) == device["worker_exit_sha256"], "head-dot worker excerpt")
    require(not device["cuda_gate_committed"] and device["a100_development_cells_completed"] == 0 and
            device["prospective_cells_completed"] == 0, "head-dot device results were opened")
    require(recovery["status"] == "staged_cuda_unrun" and recovery["diagnostic_study_cells_permitted"] == 0 and
            recovery["study_timeout_seconds"] == plan["study_timeout_seconds"], "head-dot recovery scope")
    print(f"head dot verified CPU gate and A100 startup boundary, 0/{len(plan['study_seeds']) * len(plan['widths'])} cells")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, help="optional copy of the pinned public Digits gzip")
    parser.add_argument("--uci", type=Path, help="optional copy of the pinned official UCI ZIP")
    args = parser.parse_args()
    if (args.digits is None) != (args.uci is None):
        parser.error("use both --digits and --uci for the input provenance check")
    training = read_json("training-receipt.json")
    if args.digits is not None:
        verify_public_inputs(args.digits, args.uci, training["public_inputs"], training["uci_corpus_verification"])
    path = HERE / "training-cells.csv"
    require(digest(path.read_bytes()) == training["training_cells_csv_sha256"], "compact CSV hash")
    with path.open(newline="") as source:
        rows = list(csv.DictReader(source))
    require({row["study"] for row in rows} == training["studies"].keys(), "unexpected study in the endpoint CSV")
    for name, study in training["studies"].items():
        verify_study(name, study, (row for row in rows if row["study"] == name))
    verify_head_dot(training["public_source_commit"])


if __name__ == "__main__":
    main()
