#!/usr/bin/env python3
"""Extend the pinned public C2a graph comparison along the output-row axis."""

import argparse
from fractions import Fraction
from hashlib import file_digest
import json
import math
from pathlib import Path
import re

import numpy as np
import torch

import compare
import receipts
import round_graph as pinned


OUTPUTS = (128, 256)
BANK_BLOCK = 16
CHECKPOINT_HASH = "88c142557820ccad55bb59756bfcfcf891de9cc6202816bd346445188a0ed342"
ANCHORS = {
    "qualia": "144c0e82976273809b6c16e99da2f1701f6408b53dff204fd9518d3d8d8a72f7",
    "mac": "c3eab401edb438c4f2ec0c7bb525fee4e49b13557307d8a0e3326eda9df87a6a",
}
RUNNER_SHA256 = {
    pinned: "4ff68673c48ca36861e1fbc9a54f4fd3ac6b2d12f071d88f74ec01abf0b76f43",
    compare: "52c004bf5e747f74c548c3f993675acb3aabce1c5f6b14d97211ca907b3773aa",
    receipts: "eae85f639976f74f4d468de215a0a68a17a2d0380977cab2afe4a3d241cc7231",
}
MATCHED_ENV = ("NVIDIA A100-SXM4-80GB", "2.11.0+cu128", "12.8")
MAX_BOUNDARY_SITES_PER_BANK = 8


def file_hash(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def source_pins():
    for module, expected in RUNNER_SHA256.items():
        if file_hash(Path(module.__file__)) != expected:
            raise ValueError(f"Prior comparison source changed: {module.__name__}")
    local_sources = {name: file_hash(Path(__file__).with_name(name)) for name in ("sweep.py", "run.sh")}
    return local_sources | {module.__name__: value for module, value in RUNNER_SHA256.items()} | compare.source_pins()


def read_anchor(args):
    cpu = args.reference / "cpu-gate.json"
    capture = args.reference / "capture.json"
    trace = args.reference / "panels.npz"
    if file_hash(cpu) != ANCHORS[args.anchor]:
        raise ValueError("Prior 16-output CPU gate did not match its archived digest")
    narrow = receipts.read(cpu)
    if (file_hash(capture) != narrow["capture_sha256"]
            or file_hash(trace) != narrow["trace_sha256"]):
        raise ValueError("Prior public capture or trace changed")
    return narrow, receipts.read(capture), trace


def bank_indices(outputs):
    pairs = np.arange(2 * outputs).reshape(-1, 2, BANK_BLOCK)
    return tuple(pairs[:, bank, :].ravel() for bank in range(2))


def setup(x32, weights32, outputs, device):
    # Assemble FP32 banks on the host before placement. The measured setup uses
    # the same FP64 placement, row scale and ridge as the earlier comparison.
    x = torch.tensor(x32, device=device, dtype=torch.float64)
    weights = torch.tensor(weights32, device=device, dtype=torch.float64)
    scale = weights.abs().amax(dim=1, keepdim=True) / pinned.rounding.LEVELS
    weights /= torch.where(scale == 0, 1, scale)
    ridge = pinned.DAMPING * float(x.square().sum()) / x.shape[1]
    if not (math.isfinite(ridge) and ridge > 0):
        raise ValueError("Invalid ridge")
    return x, tuple(weights.split(outputs)), ridge


def bank_weights(full, outputs):
    return np.concatenate(tuple(full[index] for index in bank_indices(outputs)))


def dyadic_words(values):
    ratios = [float(value).as_integer_ratio() for value in values]
    denominator = max(denominator for _, denominator in ratios)
    words = [numerator * (denominator // old) for numerator, old in ratios]
    return np.array(words, dtype=object), denominator


def f32_words(values):
    # Binary32 significands fit in 24 bits. This panel's common scaled
    # integers also fit in int64 before conversion to arbitrary precision.
    exponents = np.frexp(values)[1]
    scale = max(0, 24 - int(exponents[values != 0].min(initial=24)))
    scaled = np.ldexp(values, scale)
    if np.abs(scaled).max() >= 2**63 or not np.array_equal(scaled, np.trunc(scaled)):
        raise ValueError("Public activation words cannot use the chosen dyadic encoding")
    return scaled.astype(np.int64).astype(object), 1 << scale


def cell_gap(center, code):
    edges = [Fraction(2 * code + side, 2) for side in (-1, 1) if code * side != 3]
    return min((center - edge) * (1 if edge < code else -1) for edge in edges)


def correct_cell(center, expected, gap, error_sq):
    code = min(max(round(center), -3), 3)
    return code == expected and (error_sq == 0 or (gap > 0 and gap**2 > error_sq))


def boundary_witnesses(x, weight, ridge, truth, margin):
    rows_cols = np.argwhere(margin <= pinned.CENTER_TOL)
    if not len(rows_cols):
        return []
    if len(rows_cols) > MAX_BOUNDARY_SITES_PER_BANK:
        raise ValueError("Too many near-boundary sites for the bounded independent audit")

    activations, x_denominator = f32_words(x)
    ridge_exact = Fraction(ridge)
    witnesses = []
    for row, col in rows_cols:
        suffix = x[:, col:]
        system = suffix @ suffix.T
        system.flat[::len(x) + 1] += ridge
        approximate = np.linalg.solve(system, suffix[:, 0])
        solution, solution_denominator = dyadic_words(approximate)
        weight_words, weight_denominator = dyadic_words(weight[row, :col + 1])
        delta = truth[row, :col].astype(object) * weight_denominator - weight_words[:-1]
        prefix_residual = activations[:, :col] @ delta

        # Evaluate the suffix-system residual from exact dyadic words. With
        # A = X_suffix X_suffix.T + ridge I, ||A^-1||_2 <= 1 / ridge.
        tail = activations[:, col:]
        gram_product = tail @ (tail.T @ solution)
        gram_denominator = x_denominator**2 * solution_denominator
        ridge_denominator = ridge_exact.denominator * solution_denominator
        residual_denominator = max(gram_denominator, ridge_denominator, x_denominator)
        residual = (gram_product * (residual_denominator // gram_denominator)
                    + solution * ridge_exact.numerator * (residual_denominator // ridge_denominator)
                    - tail[:, 0] * (residual_denominator // x_denominator))
        prefix_denominator = x_denominator * weight_denominator
        error_sq = Fraction(
            int((prefix_residual @ prefix_residual) * (residual @ residual)),
            (prefix_denominator * residual_denominator)**2,
        ) / ridge_exact**2
        center = Fraction(int(weight_words[-1]), weight_denominator) - Fraction(
            int(prefix_residual @ solution), prefix_denominator * solution_denominator,
        )
        expected = int(truth[row, col])
        gap = cell_gap(center, expected)
        if not correct_cell(center, expected, gap, error_sq):
            raise AssertionError(f"Independent residual enclosure cannot confirm code at row {row}, column {col}")
        witnesses.append({
            "bank_row": int(row), "column": int(col), "code": expected,
            "fp64_cell_margin": float(margin[row, col]),
            "exact_enclosure_center_ratio": [center.numerator, center.denominator],
            "exact_enclosure_center_cell_margin_ratio": [gap.numerator, gap.denominator],
            "exact_residual_error_bound_squared_ratio": [error_sq.numerator, error_sq.denominator],
        })
    return witnesses


def audit_bank(x, weight, ridge, truth, dense, sample, prior_bank, label):
    blocked, dense_centers = pinned.replay.dense_round(weight, dense, pinned.BLOCK, audit=True)
    sampled, sample_centers = pinned.replay.sample_round(x, weight, sample, audit=True)
    expected = pinned.codes_hash(truth)
    pinned.expect_codes(blocked, expected, f"{label} blocked feature")
    pinned.expect_codes(sampled, expected, f"{label} blocked sample")
    pinned.expect_codes(truth[:BANK_BLOCK], prior_bank["codes_sha256"], f"{label} 16-output prefix")
    margin = torch.minimum(pinned.rounding.margin_to_cell(dense_centers, truth),
                           pinned.rounding.margin_to_cell(sample_centers, truth))
    minimum_margin = float(margin.min())
    center_gap = float((sample_centers - dense_centers).abs().max())
    if (not math.isfinite(minimum_margin) or not math.isfinite(center_gap)
            or minimum_margin < 0 or center_gap > pinned.CENTER_TOL):
        raise AssertionError(f"{label}: public FP64 center gate failed (margin {minimum_margin}, gap {center_gap})")
    return {
        "code_count": truth.numel(),
        "codes_sha256": expected,
        "prior_16_codes_sha256": prior_bank["codes_sha256"],
        "min_cell_margin": minimum_margin,
        "sample_max_abs_center_error": center_gap,
        "boundary_witnesses": boundary_witnesses(x.numpy(), weight.numpy(), ridge, truth.numpy(), margin.numpy()),
        **pinned.independent_sites(x, weight, ridge, truth, dense_centers, margin, label),
    }


def audit_panel(panel, x32, weights32, narrow):
    device = torch.device("cpu")
    max_outputs = max(OUTPUTS)
    x, biggest_banks, ridge = setup(x32, bank_weights(weights32, max_outputs), max_outputs, device)
    if not math.isclose(ridge, narrow["ridge"], rel_tol=1e-13, abs_tol=0):
        raise AssertionError(f"{panel}: CPU ridge differs from prior calibration")

    # The unblocked FP64 reference uses a separate scalar-by-column update.
    # Its elementwise operations are independent across output rows.
    combined = torch.cat(biggest_banks)
    unblocked = pinned.rounding.dense_suffix(x, combined, ridge, combined[:, :0]).split(max_outputs)
    dense = pinned.replay.dense_factor(x, ridge)
    sample = pinned.replay.sample_factor(x, ridge, pinned.BLOCK)
    widths = {}
    for outputs in OUTPUTS:
        banks = []
        for bank, weight in enumerate(biggest_banks):
            label = f"{panel}, {outputs} outputs, bank {bank}"
            pinned.mark(f"cpu_check {label}")
            banks.append(audit_bank(x, weight[:outputs].contiguous(), ridge, unblocked[bank][:outputs],
                                    dense, sample, narrow["banks"][bank], label))
        if banks[0]["codes_sha256"] == banks[1]["codes_sha256"]:
            raise AssertionError(f"{panel}: switched banks must differ")
        widths[str(outputs)] = banks
    return {
        "ridge": ridge,
        "calibration_f32le_sha256": pinned.array_hash(x32),
        "weights_f32le_sha256": pinned.array_hash(weights32),
        "widths": widths,
    }


def cpu_gate(args, sources):
    from safetensors import safe_open

    narrow, capture, trace = read_anchor(args)
    if (capture["checkpoint_sha256"]["model.safetensors"] != CHECKPOINT_HASH
            or file_hash(args.checkpoint) != CHECKPOINT_HASH):
        raise ValueError("Public Qwen checkpoint did not match the original pinned capture")
    x, carry_banks, carry = compare.fixture()
    if carry != receipts.carry_fixture(narrow["ties"]):
        raise ValueError("Padded corrected-tie control differs from the prior CPU gate")

    arrays, panels = {}, {}
    with safe_open(args.checkpoint, framework="pt", device="cpu") as weights:
        for panel, (_, width) in pinned.PANELS.items():
            x32, weights32 = pinned.public_inputs(trace, capture, panel)
            projection = capture["panels"][panel]["projection"]
            tensor = weights.get_slice(projection + ".weight")
            if tensor.get_shape() != [896, width] or tensor.get_dtype() != "BF16":
                raise ValueError(f"{projection}: unexpected public projection shape or dtype")
            full = np.asarray(tensor[:2 * max(OUTPUTS), :].float().numpy(), dtype="<f4", order="C")
            if not np.isfinite(full).all() or not np.array_equal(full[:len(weights32)], weights32):
                raise ValueError(f"{projection}: saved public weights changed")
            panels[panel] = audit_panel(panel, x32, full, narrow["panels"][panel])
            arrays[f"{panel}_w"] = full
    weight_archive = args.run / "weights.npz"
    with weight_archive.open("xb") as stream:
        np.savez(stream, **arrays)
    return {
        "kind": "c2a_wider_cpu",
        "anchor": args.anchor,
        "anchor_sha256": ANCHORS[args.anchor],
        "capture_sha256": narrow["capture_sha256"],
        "trace_sha256": narrow["trace_sha256"],
        "checkpoint_sha256": CHECKPOINT_HASH,
        "weights_npz_sha256": file_hash(weight_archive),
        "sources": sources,
        "panels": panels,
        "carry_probe": carry,
        "probe_shape": [*x.shape, len(carry_banks[0])],
        "ties": narrow["ties"],
        "bank_checkpoint_rows": {str(outputs): [rows.tolist() for rows in bank_indices(outputs)]
                                 for outputs in OUTPUTS},
        "torch": torch.__version__,
        "numpy": np.__version__,
        "threads": torch.get_num_threads(),
    }


def cuda_env(report):
    return report["device"], report["torch"], report["cuda"]


def check_witnesses(bank, width, outputs):
    margin = bank["min_cell_margin"]
    witnesses = bank["boundary_witnesses"]
    if (not math.isfinite(margin) or margin < 0 or (margin <= pinned.CENTER_TOL) != bool(witnesses)
            or len(witnesses) > MAX_BOUNDARY_SITES_PER_BANK):
        raise ValueError("CPU gate did not account for the closest rounding boundaries")
    for site in witnesses:
        center = Fraction(*site["exact_enclosure_center_ratio"])
        gap = Fraction(*site["exact_enclosure_center_cell_margin_ratio"])
        error_sq = Fraction(*site["exact_residual_error_bound_squared_ratio"])
        code = site["code"]
        if (not 0 <= site["bank_row"] < outputs or not 0 <= site["column"] < width
                or not margin <= site["fp64_cell_margin"] <= pinned.CENTER_TOL
                or not -3 <= code <= 3 or gap != cell_gap(center, code) or error_sq < 0
                or not correct_cell(center, code, gap, error_sq)):
            raise ValueError("Invalid independent suffix boundary witness")


def check_gate(run, sources):
    cpu = receipts.read(run / "cpu-gate.json")
    if (cpu["kind"] != "c2a_wider_cpu" or cpu["anchor"] != "qualia"
            or cpu["anchor_sha256"] != ANCHORS["qualia"]
            or cpu["checkpoint_sha256"] != CHECKPOINT_HASH or cpu["sources"] != sources
            or set(cpu["panels"]) != set(pinned.PANELS)
            or cpu["bank_checkpoint_rows"] != {str(outputs): [rows.tolist() for rows in bank_indices(outputs)]
                                               for outputs in OUTPUTS}):
        raise ValueError("Qualia wider-output CPU gate did not match the prespecified sweep")
    for panel, (_, width) in pinned.PANELS.items():
        widths = cpu["panels"][panel]["widths"]
        if set(widths) != set(map(str, OUTPUTS)):
            raise ValueError("CPU gate did not cover both output counts")
        for outputs in OUTPUTS:
            banks = widths[str(outputs)]
            hashes = [bank["codes_sha256"] for bank in banks]
            if (len(set(hashes)) != 2 or len(hashes) != 2
                    or not all(re.fullmatch(r"[0-9a-f]{64}", h) for h in hashes)
                    or any(bank["code_count"] != width * outputs for bank in banks)):
                raise ValueError("CPU gate did not pin all switched-bank codes")
            for bank in banks:
                check_witnesses(bank, width, outputs)
    return cpu


def check_probe(run, cpu):
    if (run / "probe.exit").read_text().strip() != "0":
        raise ValueError("Direct graph probe did not exit successfully")
    probe = receipts.read(run / "probe.json")
    if cuda_env(probe) != MATCHED_ENV:
        raise ValueError("CUDA runtime differs from the prior A100 comparison")
    receipts.verify_probe(probe, cpu, cpu)


def worker(args, sources):
    cpu = check_gate(args.run, sources)
    check_probe(args.run, cpu)
    narrow, capture, trace = read_anchor(args)
    weight_archive = args.run / "weights.npz"
    if (cpu["capture_sha256"] != narrow["capture_sha256"]
            or cpu["trace_sha256"] != narrow["trace_sha256"]
            or cpu["ties"] != narrow["ties"]
            or cpu["weights_npz_sha256"] != file_hash(weight_archive)):
        raise ValueError("Wider inputs differ from the frozen CPU gate")

    panel, outputs = args.panel, args.outputs
    panel_pin = cpu["panels"][panel]
    wide_pins = panel_pin["widths"][str(outputs)]
    if [bank["prior_16_codes_sha256"] for bank in wide_pins] != [
        bank["codes_sha256"] for bank in narrow["panels"][panel]["banks"]
    ]:
        raise ValueError("CPU code pins did not anchor to the same narrow banks")
    x32, old_weights = pinned.public_inputs(trace, capture, panel)
    with np.load(weight_archive, allow_pickle=False) as archive:
        if set(archive.files) != {f"{name}_w" for name in pinned.PANELS}:
            raise ValueError("Unexpected weight archive members")
        weights32 = archive[f"{panel}_w"]
    if (weights32.shape != (2 * max(OUTPUTS), x32.shape[1])
            or weights32.dtype != np.dtype("<f4") or not np.isfinite(weights32).all()
            or not np.array_equal(weights32[:len(old_weights)], old_weights)
            or pinned.array_hash(weights32) != panel_pin["weights_f32le_sha256"]
            or pinned.array_hash(x32) != panel_pin["calibration_f32le_sha256"]):
        raise ValueError("Weight or calibration words differ from the CPU gate")

    weights = bank_weights(weights32, outputs)
    device = torch.device("cuda:0")
    pinned.mark(f"worker_begin {panel} {outputs} {args.first}")
    init_ms = compare.initialize(device)
    (x, banks, ridge), placement_ms = pinned.rounding.timed(lambda: setup(x32, weights, outputs, device), device)
    if not math.isclose(ridge, panel_pin["ridge"], rel_tol=1e-13, abs_tol=0):
        raise AssertionError("Public CUDA ridge differs from CPU")
    hashes = tuple(bank["codes_sha256"] for bank in wide_pins)
    rounds = compare.run_rounds(x, banks, ridge, hashes, args.first, receipts.PAIRS)
    pinned.mark(f"worker_pass {panel} {outputs} {args.first}")
    return {
        "kind": "c2a_wider_panel", "panel": panel, "outputs": outputs, "first_arm": args.first,
        "device": torch.cuda.get_device_name(device), "torch": torch.__version__, "cuda": torch.version.cuda,
        "cpu_gate_sha256": file_hash(args.run / "cpu-gate.json"),
        "probe_sha256": file_hash(args.run / "probe.json"),
        "ridge": ridge, "cuda_init_ms": init_ms, "placement_normalization_ms": placement_ms,
        "rounds": rounds,
    }


def verify(args, sources):
    run = args.run
    cpu = check_gate(run, sources)
    check_probe(run, cpu)
    gate, probe = (file_hash(run / name) for name in ("cpu-gate.json", "probe.json"))
    panels = {}
    for panel in args.panels:
        samples, width = pinned.PANELS[panel]
        panel_pin = cpu["panels"][panel]
        panels[panel] = {}
        for outputs in OUTPUTS:
            hashes = [bank["codes_sha256"] for bank in panel_pin["widths"][str(outputs)]]
            treatments = {}
            for arm in receipts.ARMS:
                name = f"{panel}-{outputs}-{arm}"
                path = run / f"{name}.json"
                if (run / f"{name}.exit").read_text().strip() != "0":
                    raise ValueError(f"Worker failed: {name}")
                report = receipts.read(path)
                if ((report["kind"], report["panel"], report["outputs"], report["first_arm"])
                        != ("c2a_wider_panel", panel, outputs, arm)
                        or (report["cpu_gate_sha256"], report["probe_sha256"]) != (gate, probe)
                        or cuda_env(report) != MATCHED_ENV
                        or not math.isclose(report["ridge"], panel_pin["ridge"], rel_tol=1e-13, abs_tol=0)):
                    raise ValueError(f"Invalid worker receipt: {name}")
                receipts.check_rounds(report["rounds"], hashes, (samples, width, outputs), receipts.PAIRS, arm)
                treatments[arm] = {"sha256": file_hash(path), **receipts.summary(report)}
            panels[panel][str(outputs)] = {
                "shape": [samples, width, outputs],
                "verified_paired_graph_codes": width * outputs * receipts.PAIRS * len(receipts.ARMS)**2,
                "first_arm_only": {arm: treatments[arm][arm] for arm in receipts.ARMS},
                "first_arm_treatments": treatments,
            }
    return {"kind": "c2a_wider_verified", "cpu_gate_sha256": gate, "probe_sha256": probe,
            "device": MATCHED_ENV[0], "torch": MATCHED_ENV[1], "cuda": MATCHED_ENV[2], "panels": panels}


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    cpu = modes.add_parser("cpu")
    cuda = modes.add_parser("cuda")
    verifier = modes.add_parser("verify")
    for mode in (cpu, cuda, verifier):
        mode.add_argument("--run", type=Path, required=True)
    for mode in (cpu, cuda):
        mode.add_argument("--reference", type=Path, required=True)
    cpu.add_argument("--anchor", choices=ANCHORS, default="qualia")
    cpu.add_argument("--checkpoint", type=Path, required=True)
    cuda.set_defaults(anchor="qualia")
    cuda.add_argument("--panel", choices=pinned.PANELS, required=True)
    cuda.add_argument("--outputs", type=int, choices=OUTPUTS, required=True)
    cuda.add_argument("--first", choices=receipts.ARMS, required=True)
    verifier.add_argument("--panels", choices=pinned.PANELS, nargs="+", default=["p0", "p1"])
    args = parser.parse_args()
    torch.set_num_threads(1)
    sources = source_pins()
    action = {"cpu": cpu_gate, "cuda": worker, "verify": verify}[args.mode]
    print(json.dumps(action(args, sources), indent=2, sort_keys=True, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
