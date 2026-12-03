#!/usr/bin/env python3
"""Recheck the C3a stripe receipt and recompute paired latency statistics."""

import argparse
from hashlib import sha256
from importlib.util import find_spec
import json
import math
from pathlib import Path

import numpy as np

import gate as public_gate


WIDTH, LEVELS, CODES = public_gate.WIDTH, public_gate.LEVELS, public_gate.FINITE_CODES
CELLS, STRIPES, BLOCK = CODES // WIDTH, 8, 256
THREADS, WARMUPS, REPEATS = 4, 4, 16
CHUNK_SIZES = (65_536, 524_288)
ARMS = ("histogram", "stock", "packed", "striped")
PHASES = ("setup_ms", "build_ms", "query_ms", "fallback_ms", "total_ms")
FALLBACK_FIELDS = ("refined_cells", "refined_samples", "fallback_read_bf16_bytes", "fallback_read_samples",
                   "fallback_count_bytes", "fallback_lookup_bytes", "fallback_ms")
STATE_BYTES = {"histogram": 8 * CODES, "stock": 16 * CELLS, "packed": 8 * CELLS,
               "striped": 8 * CELLS * (STRIPES + 1)}
CONTROL_CASES = (
    ("near-low", (1.5078125, 2.0), 0, False),
    ("near-high", (1.5078125, 2.0), 1, False),
    ("tie", (1.0, 2.0), 0, True),
    ("tie-fallback", (1.0, 1.5078125), 0, False),
)
A100 = "NVIDIA A100-SXM4-80GB"
QUALIA_BF16 = "edfc6893477f7fa0246253488ae0e0c9c2a29f94585735717f3cef3797685cf5"
STOCK_SHA = "7becfea4b726c82c5149103825aae9353267be9c18c139c490239d3f2753eb4e"
PACKED_SHA = "d8e474889e5e9bfd359136bfb61d1416e28addee35da1160e0b7db024052aed8"
PUBLIC_GATE_SHA = "7199bb470cbf972416e07d317ea153d6c0dd244afc199722e92777c2033d2991"
require = public_gate.require


def checksum(path):
    return sha256(path.read_bytes()).hexdigest()


def sources(stock_path, packed_path):
    here = Path(__file__).resolve()
    frozen = {"stock": (stock_path, STOCK_SHA), "packed": (packed_path, PACKED_SHA),
              "public_gate": (Path(public_gate.__file__), PUBLIC_GATE_SHA)}
    digests = {name: checksum(path) for name, (path, _) in frozen.items()}
    require(all(digests[name] == want for name, (_, want) in frozen.items()), "pinned source changed")
    return {**digests, "striped": checksum(here.with_name("run_striped.py")), "verifier": checksum(here)}


def scale_bank():
    bank = np.geomspace(2.0**-5, 32.0, 32).astype("<f4")
    require(sha256(bank.tobytes()).hexdigest() == public_gate.BANK_SHA, "bank digest changed")
    return bank


def arm_order(index):
    offset = index % len(ARMS)
    return list(ARMS[offset:] + ARMS[:offset])


def check_input(pin_path, trace, device):
    pin = json.loads(pin_path.read_bytes())
    require(pin["bank_sha256"] == public_gate.BANK_SHA and pin["winner"] == 5 and
            int(pin["certificate_margin_integer"]) > 0 and pin["reread_bf16_bytes"] == 0,
            "the pin does not qualify the width-16 prose decision")
    require(pin["samples"] == math.prod(public_gate.SHAPE), "the prose sample count has changed")
    if device == "cuda:0":
        require(pin["input_bf16_sha256"] == QUALIA_BF16, "expected the already certified Qualia words")
    if trace is not None:
        require(public_gate.inspect(trace) == pin, "the independent public gate disagrees with the frozen pin")
    return pin


def independent_stripes(words, chunk_sizes):
    """Compute exact counts by magnitude code before taking offset moments."""
    histogram = np.zeros(STRIPES * CODES, dtype=np.int64)
    start = 0
    for length in chunk_sizes:
        stop = start + length
        codes = words[start:stop] & 0x7FFF
        require(len(codes) == length and np.all(codes < CODES), "missing or nonfinite BF16 words")
        stripes = np.arange(length, dtype=np.int64) // BLOCK % STRIPES
        histogram += np.bincount(stripes * CODES + codes, minlength=histogram.size)
        start = stop
    require(start == words.size, "chunk sizes do not cover the BF16 words")
    counts = histogram.reshape(STRIPES, CELLS, WIDTH)
    return np.stack((counts.sum(axis=-1), counts @ np.arange(WIDTH, dtype=np.int64)), axis=1)


def moment_receipt(stripe_moments, radix):
    counts = stripe_moments[:, 0, :]
    packed_words = stripe_moments[:, 0] * radix + stripe_moments[:, 1]
    moments = stripe_moments.sum(axis=0)
    hottest = int(moments[0].argmax())
    return {
        "radix": radix,
        "moments_i64le_sha256": sha256(moments.astype("<i8", copy=False).tobytes()).hexdigest(),
        "packed_i64le_sha256": sha256(packed_words.sum(axis=0).astype("<i8", copy=False).tobytes()).hexdigest(),
        "stripes_i64le_sha256": sha256(packed_words.astype("<i8", copy=False).tobytes()).hexdigest(),
        "samples": int(moments[0].sum()),
        "occupied_cells": int(np.count_nonzero(moments[0])),
        "hottest_cell": hottest,
        "hottest_cell_count": int(moments[0, hottest]),
        "hottest_cell_stripe_counts": counts[:, hottest].tolist(),
        "maximum_stripe_cell_count": int(counts.max()),
    }


def stats(values):
    percentiles = np.quantile(values, [0.5, 0.95]).tolist()
    return {"p50_ms": percentiles[0], "p95_ms": percentiles[1]}


def verify_cadence(case, pin):
    size = case["chunk_values"]
    require(case["chunk_count"] == math.ceil(pin["samples"] / size), "reported chunk count differs")
    decision = {"gain_sha256": pin["gain_sha256"], "winner": pin["winner"], "certified": True,
                "reread_bf16_bytes": 0, "certificate_margin_integer": pin["certificate_margin_integer"],
                "state_bytes": STATE_BYTES}
    require(case["decision"] == decision, "gain, certificate, reread or storage check differs")
    moments = case["moments"]
    require(moments["samples"] == pin["samples"] and moments["occupied_cells"] == pin["occupied_cells"] and
            moments["radix"] == 1 << (pin["samples"] * (WIDTH - 1)).bit_length(), "moment population differs")
    counts = moments["hottest_cell_stripe_counts"]
    require(len(counts) == STRIPES and sum(counts) == moments["hottest_cell_count"] and
            max(counts) <= moments["maximum_stripe_cell_count"] <= moments["hottest_cell_count"],
            "inconsistent CTA stripe counts")

    rounds = case["rounds"]
    require(len(rounds) == REPEATS, "timed round count differs")
    for index, round_ in enumerate(rounds, WARMUPS):
        require(round_["order"] == arm_order(index) and set(round_["ms"]) == set(ARMS), "arm rotation differs")
        for arm, phases in round_["ms"].items():
            require(set(phases) == set(PHASES) and
                    all(math.isfinite(value) and value >= 0 for value in phases.values()),
                    f"{arm} has invalid phase measurements")
            require(phases["fallback_ms"] == 0 and
                    math.isclose(phases["total_ms"], math.fsum(phases[k] for k in PHASES[:-1]),
                                 rel_tol=1e-12, abs_tol=1e-12), f"{arm} charged total differs")
    phases = {arm: {phase: stats([r["ms"][arm][phase] for r in rounds]) for phase in PHASES} for arm in ARMS}
    paired = {}
    for reference in ("histogram", "packed"):
        delta = [r["ms"]["striped"]["total_ms"] - r["ms"][reference]["total_ms"] for r in rounds]
        paired[reference] = {**stats(delta), "rounds_striped_faster": sum(difference < 0 for difference in delta)}
    return {"chunk_values": size, "chunk_count": case["chunk_count"], "moments": moments, "decision": decision,
            "phase_ms": phases, "paired_striped_minus_reference": paired}


def verify_report(report, pin, pin_path, device, source, cpu_reference):
    require(report["pin_sha256"] == checksum(pin_path) and
            report["input_bf16_sha256"] == pin["input_bf16_sha256"] and
            report["bank_sha256"] == pin["bank_sha256"] and
            report["input_bf16_bytes"] == 2 * pin["samples"], "report uses a different operand or bank")
    require(report["source_sha256"] == source, "report uses different code")
    setup = report["setup"]
    expected_setup = {"shape": list(public_gate.SHAPE), "levels": LEVELS, "width": WIDTH, "stripes": STRIPES,
                      "cta_values": BLOCK, "warmups": WARMUPS, "repeats": REPEATS, "threads": THREADS,
                      "device": device, "gpu": A100 if device == "cuda:0" else None}
    require(all(setup[key] == value for key, value in expected_setup.items()), "benchmark setup differs")
    require(bool(setup["torch"]) and bool(setup["python"]), "runtime identity is missing")
    if device == "cuda:0":
        require(bool(setup["cuda"]) and bool(setup["triton"]), "device runtime identity is missing")
        require(cpu_reference is not None, "the same-word Workspace CPU gate is required")
    decisions = {name: {"winner": winner, "certified": certified,
                        "reread_bf16_bytes": 0 if certified else 8192}
                 for name, _, winner, certified in CONTROL_CASES}
    controls = report["controls"]
    require(controls["decisions"] == decisions, "refusal and tie controls differ")
    for name, words in sentinel_words().items():
        sizes = [min(2177, words.size - start) for start in range(0, words.size, 2177)]
        radix = 1 << (words.size * (WIDTH - 1)).bit_length()
        expected = moment_receipt(independent_stripes(words.view(np.uint16), sizes), radix)
        require(controls["moments"][name] == expected, f"{name} parity control differs")
    limit = controls["limit"]
    n = limit["max_length"]
    offset_max = WIDTH - 1
    radix = 1 << (n * offset_max).bit_length()
    largest = n * (radix + offset_max)
    next_radix = 1 << ((n + 1) * offset_max).bit_length()
    require(limit == {"max_length": n, "max_length_radix": radix, "largest_word": largest} and
            largest <= (1 << 63) - 1 < (n + 1) * (next_radix + offset_max), "int64 population limit differs")
    require(tuple(row["chunk_values"] for row in report["cadences"]) == CHUNK_SIZES, "wrong C3a cadences")
    cadences = [verify_cadence(case, pin) for case in report["cadences"]]
    require(cadences[0]["moments"] == cadences[1]["moments"], "aligned cadences changed the stripe partition")
    if cpu_reference is not None:
        require(report["controls"] == cpu_reference["controls"] and
                [row["moments"] for row in cadences] == [row["moments"] for row in cpu_reference["cadences"]],
                "device moment words differ from the frozen Workspace CPU reference")
    return {"setup": setup, "source_sha256": source, "pin_sha256": report["pin_sha256"],
            "input_bf16_sha256": pin["input_bf16_sha256"], "bank_sha256": pin["bank_sha256"],
            "controls": controls, "cadences": cadences}


def sentinel_words():
    mixed = np.repeat(np.array([0, -32768, 1, 127, 128, 0x3F81, -16255, 0x7F7F, -129],
                               dtype=np.int16), BLOCK)
    hot = np.full(8195, 0x7F7F, dtype=np.int16)
    hot[1::2] = -129
    return {"hot": hot, "mixed": mixed}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu", "cuda:0"), required=True)
    parser.add_argument("--pin", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--trace", type=Path)
    parser.add_argument("--cpu-reference", type=Path)
    args = parser.parse_args()
    source = sources(Path(find_spec("replay_tc_c3_deferred").origin), Path(find_spec("run_packed").origin))
    pin = check_input(args.pin, args.trace, args.device)
    cpu_reference = None
    if args.cpu_reference is not None:
        cpu_reference = verify_report(json.loads(args.cpu_reference.read_bytes()), pin, args.pin, "cpu", source, None)
    report = verify_report(json.loads(args.report.read_bytes()), pin, args.pin, args.device, source, cpu_reference)
    print(json.dumps({**report, "report_sha256": checksum(args.report),
                      "cpu_reference_sha256": checksum(args.cpu_reference) if args.cpu_reference else None},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
