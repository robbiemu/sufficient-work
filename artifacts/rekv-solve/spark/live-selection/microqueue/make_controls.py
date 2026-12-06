#!/usr/bin/env python3
"""Export equal-input microqueue controls with an independent scalar oracle."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import struct
import sys

MAGIC = b"REKVMQ01"
HEADS = 6
SLOTS = 16
NO_PAGE = 0xFFFF
STOP = 0xFFFFFFFF
FALLBACK = 0xFFFFFFFE
HIGHEST = 0
AGGREGATE = 1
PRESSURE_LIMIT = 0.05
EXACT_KV_BYTES = 16_384
PUBLIC = {
    "pg19-L0-g1.npz": "f1206df1b18b48b566069e448739403df678a21606ccbed9f78397f7b2540e48",
    "pg19-L27-g0.npz": "851fda8bec48172824e4a5d201b0c31ac0fe93b5eea3b9a9f4bc03d676765ed8",
    "ruler-L0-g1.npz": "614971d41c0748dda762e92d517a34255acf49fd65ba288c20640b773e0484c7",
    "ruler-L27-g0.npz": "ed45a3f02d57f5024cf7b267bf461e47209576c9bd156c453f2f3be3061c599b",
}
FROZEN = {
    "common.py": "1d4247b2fdc8266b59b7a2efec0086d2612ab25d70bde26960c8e42e1527cad8",
    "covrich.py": "9f0f5c3da562f107e969ea881b705a00fd01db27ffe7115a294d2769d685d9dd",
    "rich.py": "d5dd923299ade2eb472e0ee723fd35b2aa2b76cd1494f468791cd2ac7b4855dd",
}
# head count is fixed by the GQA group, each record is a page ID and six codes.
RECORD = struct.Struct("<H6B")
OBSERVATION = struct.Struct("<6dI")
INPUT_BYTES = RECORD.size * SLOTS + OBSERVATION.size


def digest(data):
    return hashlib.sha256(data).hexdigest()


def packet(records, pressure, eligible, fixed_slot, mode, passed):
    if len(records) > SLOTS or mode not in (HIGHEST, AGGREGATE):
        raise ValueError("invalid queue size or selector")
    if not 0 <= eligible < 1 << SLOTS or not 0 <= fixed_slot < 32:
        raise ValueError("invalid queue controls")
    padded = list(records) + [(NO_PAGE,) + (0,) * HEADS] * (SLOTS - len(records))
    control = eligible | (fixed_slot << 16) | (mode << 24) | (int(passed) << 25)
    return b"".join(RECORD.pack(*row) for row in padded) + OBSERVATION.pack(*pressure, control)


def choice(data, live):
    """Decode from serialized bytes and rank with binary64 scalar arithmetic."""
    rows = list(RECORD.iter_unpack(data[:RECORD.size * SLOTS]))
    *pressure, control = OBSERVATION.unpack_from(data, RECORD.size * SLOTS)
    eligible = [(slot, row) for slot, row in enumerate(rows) if (control >> slot) & 1]
    fixed_slot = (control >> 16) & 31
    mode = (control >> 24) & 1
    passed = bool((control >> 25) & 1)
    if (
        bool(control & ~0x031FFFFF)
        or any(not math.isfinite(p) or p < 0 for p in pressure)
        or any(row[0] == NO_PAGE for _, row in eligible)
        or (passed and max(pressure) > PRESSURE_LIMIT)
    ):
        return FALLBACK
    if passed:
        return STOP
    if not eligible or max(pressure) <= PRESSURE_LIMIT:
        return FALLBACK
    if not live:
        return next((row[0] for slot, row in eligible if slot == fixed_slot), FALLBACK)

    if mode == HIGHEST:
        high = max(range(HEADS), key=pressure.__getitem__)
        return max(eligible, key=lambda entry: entry[1][1 + high])[1][0]

    return aggregate_choice(eligible, [p - PRESSURE_LIMIT for p in pressure])


def aggregate_choice(eligible, demands):
    def covered(entry):
        codes = entry[1][1:]
        fractions = [
            (2.0 ** ((code - 284) / 16) if code else 0.) / max(demand, 1e-10)
            for code, demand in zip(codes, demands)
            if demand > 0.
        ]
        return sum(min(value, 1.) for value in fractions) + 0.001 * sum(
            value / (1. + value) for value in fractions
        )

    return max(eligible, key=covered)[1][0]


def describe(data, mode, kind):
    pressure = OBSERVATION.unpack_from(data, RECORD.size * SLOTS)[:-1]
    return {
        "source": kind,
        "rule": "highest" if mode == HIGHEST else "aggregate",
        "input_sha256": digest(data),
        "guarded_pressure": [p if math.isfinite(p) else repr(p) for p in pressure],
        "expected": {"fixed": choice(data, False), "live": choice(data, True)},
    }


def synthetic():
    normal = [(91, 218, 0, 0, 0, 0, 0), (12, 206, 206, 0, 0, 0, 0)]
    tied = [(91, 220, 210, 0, 0, 0, 0), (12, 220, 210, 0, 0, 0, 0)]
    varied = [
        (100 + i, 204, 185, 201, 230, 222, i * 17)
        for i in range(SLOTS)
    ]
    late = (.06, .06, .01, .02, .01, .02)
    passing = (.03, .04, .05, .02, .01, .02)
    six = (.07, .06, .058, .061, .052, .063)
    tiny = (math.nextafter(PRESSURE_LIMIT, 1.), 0., .01, .03, .04, .05)
    cases = [
        ("highest_head_tie", normal, late, 3, 1, HIGHEST, False, (12, 91)),
        ("aggregate_covers_two_heads", normal, late, 3, 0, AGGREGATE, False, (91, 12)),
        ("aggregate_stable_record_tie", tied, late, 3, 1, AGGREGATE, False, (12, 91)),
        ("aggregate_saturated_tie_term",
         [(91, 211, 0, 0, 0, 0, 0), (12, 224, 0, 0, 0, 0, 0)], late, 3, 0, AGGREGATE, False,
         (91, 12)),
        ("inactive_best_page", normal, late, 2, 1, HIGHEST, False, (12, 12)),
        ("ineligible_fixed_slot", normal, late, 2, 0, AGGREGATE, False, (FALLBACK, 12)),
        ("passed_guard", normal, passing, 3, 0, AGGREGATE, True, (STOP, STOP)),
        ("exhausted_tape", normal, late, 0, 16, AGGREGATE, False, (FALLBACK, FALLBACK)),
        ("nonfinite_pressure", normal, (math.nan,) + late[1:], 3, 0, AGGREGATE, False, (FALLBACK, FALLBACK)),
        ("negative_pressure", normal, (-.01,) + late[1:], 3, 0, HIGHEST, False, (FALLBACK, FALLBACK)),
        ("no_deficit_failed_guard", normal, passing, 3, 0, HIGHEST, False, (FALLBACK, FALLBACK)),
        ("inconsistent_pass", normal, late, 3, 0, AGGREGATE, True, (FALLBACK, FALLBACK)),
        ("invalid_active_page", normal, late, 7, 0, HIGHEST, False, (FALLBACK, FALLBACK)),
        ("active_deficit_floor", [(13, 0, 0, 0, 0, 0, 0), (14, 90, 0, 0, 0, 0, 0)],
         tiny, 3, 0, AGGREGATE, False, (13, 14)),
        ("aggregate_tiny_deficit_refinement", [(91, 211, 0, 0, 0, 0, 0), (12, 224, 0, 0, 0, 0, 0)],
         tiny, 3, 0, AGGREGATE, False, (91, 12)),
        ("all_zero_scores", [(91, 0, 0, 0, 0, 0, 0), (12, 0, 0, 0, 0, 0, 0)],
         late, 3, 1, AGGREGATE, False, (12, 91)),
        ("all_six_heads_sixteen_records", varied, six, 65535, 13, AGGREGATE, False, (113, 115)),
        ("highest_sixteen_records_sparse", varied, (.01, .01, .03, .03, .04, .15),
         (1 << 3) | (1 << 14), 3, HIGHEST, False, (103, 114)),
    ]
    for name, rows, pressure, eligible, fixed, mode, passed, expected in cases:
        data = packet(rows, pressure, eligible, fixed, mode, passed)
        actual = choice(data, False), choice(data, True)
        if actual != expected:
            raise AssertionError(f"{name}: oracle returned {actual}, expected {expected}")
        yield name, data, describe(data, mode, "synthetic")


def get_reader(source, repository):
    for filename, expected in FROZEN.items():
        if digest((source / filename).read_bytes()) != expected:
            raise ValueError(f"frozen reader file changed: {filename}")
    directional = repository / "artifacts" / "rekv-solve" / "directional"
    os.environ["REKV_DIRECTIONAL"] = str(directional)
    sys.path.insert(0, str(source))
    filename = source / "rich.py"
    script = filename.read_text()
    signature = "def plan(x,vc,spec,ref=None,trace=False):"
    anchor = "        elif adaptive:\n            alive=live[candidate]\n"
    if script.count(signature) != 1 or script.count(anchor) != 1:
        raise ValueError("changed observation hook anchor")
    script = script.replace(signature, "def plan(x,vc,spec,ref=None,trace=False,observe=None):")
    # Capture after the original algorithm has made its choice and before it reads the next wave.
    script = script.replace(anchor, """            if observe is not None:
                observe(candidate, words, alive, pressure, st, opened, check,
                        wave if alive.any() else None, read,
                        pred(allids[live])/ratio(allids))
""" + anchor)
    module = {"__name__": "microqueue_reader_probe", "__file__": str(filename)}
    exec(compile(script, str(filename), "exec"), module)
    return module


def prepare_receipt(path, reader):
    import numpy as np

    capture_hash = digest(path.read_bytes())
    if capture_hash != PUBLIC[path.name]:
        raise ValueError(f"unexpected public capture bytes: {path.name}")
    with np.load(path, allow_pickle=False) as cap:
        sealed = int(cap["sealed"])
        words = [cap[key] for key in ("q", "k", "v")]
    q, k, v = [
        (x.astype(np.uint32) << 16).view(np.float32).astype(np.float64)
        for x in words
    ]
    if sealed % 32 or sealed >= len(k) or any(x.dtype != np.uint16 for x in words):
        raise ValueError(f"unsupported capture layout: {path.name}")
    layer0 = "-L0-" in path.name
    spec = ("zero", 1., 1.5, 70, 5, -2, 0) if layer0 else ("zero", .7, 0, 70, 3, -2, 0)
    last, direct, kb, vb = (0, 32, 8, 3) if layer0 else (64, 2, 7, 2)
    pages = sealed // 32
    regular, coarse, bypass, _ = reader["order"](pages, last, 0, direct, False)
    physical = np.r_[regular, coarse]

    def part(x):
        full = x[:sealed].reshape(pages, 32, 128)
        return full[physical], np.r_[full[bypass].reshape(-1, 128), x[sealed:]]

    ek, tk = part(k)
    ev, tv = part(v)
    header = reader["seal"](ek, ev, kb, vb, len(coarse), 6, False)
    state = reader["setup"](q, ek, ev, tk, tv, header)
    fixtures = []

    def observe(candidate, words, alive, pressure, st, opened, check, wave, prefix_reads,
                fixed_forecast):
        eligible = sum(1 << slot for slot, ok in enumerate(alive) if ok)
        fixed_slot = next((slot for slot, ok in enumerate(alive) if ok), SLOTS)
        rows = [
            (int(physical[page]), *(int(code) for code in codes))
            for page, codes in zip(candidate, words.T)
        ]
        data = packet(rows, tuple(pressure), eligible, fixed_slot, AGGREGATE, False)
        meta = describe(data, AGGREGATE, "pinned_public_cpu_replay")
        live_output = meta["expected"]["live"]
        reader_output = int(physical[wave[0]]) if wave is not None else FALLBACK
        if live_output != reader_output:
            raise ArithmeticError(f"{path.name}: reader selected {reader_output}, scalar oracle {live_output}")
        meta.update(
            capture=path.name,
            pinned_sha256=capture_hash,
            selected_by_frozen_reader=reader_output,
            prefix_exact_operand_bytes=EXACT_KV_BYTES * prefix_reads,
            eligible_page_ids=[rows[slot][0] for slot, ok in enumerate(alive) if ok],
        )

        def guard(action):
            if action >= NO_PAGE:
                return {"next_exact_operand_bytes": 0, "requested_fallback": action == FALLBACK}
            slot = next(slot for slot, row in enumerate(rows) if row[0] == action)
            _, _, bound, passed = check(next(opened(st, [candidate[slot]])))
            return {"page": action, "next_exact_operand_bytes": EXACT_KV_BYTES,
                    "all_heads_directed_guard_pass": passed, "max_checked_pressure": float(max(bound))}

        meta["untimed_fixed_after_next_action"] = guard(meta["expected"]["fixed"])
        meta["untimed_live_after_next_action"] = guard(live_output)
        eligible_rows = [(slot, row) for slot, (row, ok) in enumerate(zip(rows, alive)) if ok]
        strong_fixed = FALLBACK
        initial_only_need = fixed_forecast
        if initial_only_need.max() <= 0:
            initial_only_need = initial_only_need - initial_only_need.max() + .00001
        if eligible_rows:
            strong_fixed = aggregate_choice(eligible_rows, initial_only_need)
            # Independently reproduce the original fixed micro arm's vector calculation.
            code = words[:, alive]
            gain = np.where(code == 0, 0., 2.**((code.astype(float) - 284) / 16))
            active = initial_only_need > 0
            aa = gain[active] / np.maximum(initial_only_need[active, None], 1e-10)
            score = np.minimum(aa, 1).sum(0) + .001 * (aa / (1 + aa)).sum(0)
            original_formula = eligible_rows[int(score.argmax())][1][0]
            if strong_fixed != original_formula:
                raise ArithmeticError(f"{path.name}: frozen fixed formula disagrees with scalar oracle")
        meta["initial_only_deficit"] = initial_only_need.tolist()
        meta["untimed_initial_only_after_next_action"] = guard(strong_fixed)
        name = f"{path.stem}-decision-{len(fixtures) + 1:02d}"
        fixtures.append((name, data, meta))

    initial = state[1](state[0])
    result = reader["plan"](state, state[4](), spec, observe=observe)
    row = {
        "name": path.name,
        "pinned_sha256": capture_hash,
        "sealed_prefill_rows": sealed,
        "spec": list(spec),
        "initial_max_pressure": float(max(initial[2])),
        "late_decisions": len(fixtures),
        "reader_result": result,
    }
    return fixtures, row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--captures", type=Path)
    parser.add_argument("--reader", type=Path)
    parser.add_argument("--repository", type=Path)
    args = parser.parse_args()
    arguments = args.captures, args.reader, args.repository
    if any(arguments) and not all(arguments):
        parser.error("--captures, --reader and --repository are required together")
    fixtures = list(synthetic())
    public_rows = []
    if args.captures:
        reader = get_reader(args.reader.resolve(), args.repository.resolve())
        for name in PUBLIC:
            extra, row = prepare_receipt(args.captures / name, reader)
            fixtures.extend(extra)
            public_rows.append(row)
            print(f"{name}: {len(extra)} late decisions", flush=True)
    report = {
        "source": "matched fixed copy and live microqueue decision",
        "record_bytes_each_arm": RECORD.size * SLOTS,
        "guarded_pressure_bytes_each_arm": HEADS * 8,
        "eligibility_and_fixed_control_bytes_each_arm": 4,
        "total_input_bytes_each_arm": INPUT_BYTES,
        "output_bytes_each_arm": 4,
        "action_encoding": {"stop": STOP, "fallback": FALLBACK, "page_max": NO_PAGE - 1},
        "fixed_copy": "first eligible slot in frozen queue order, supplied as a precomputed slot",
        "initial_only_guard_control": (
            "frozen negative-pilot predictor at the matched prefix, using its original six-head "
            "forecast and the already-open page mask, with no late guarded pressure"
        ),
        "public_raw_inputs": public_rows,
        "fixtures": {},
    }
    buffer = bytearray(MAGIC + struct.pack("<I", len(fixtures)))
    for name, data, meta in fixtures:
        if not re.fullmatch(r"[A-Za-z0-9_-]{1,80}", name):
            raise ValueError(f"invalid fixture name: {name}")
        assert len(data) == INPUT_BYTES
        label = name.encode("ascii")
        buffer.extend(struct.pack("<I", len(label)))
        buffer.extend(label)
        buffer.extend(data)
        buffer.extend(struct.pack("<II", meta["expected"]["fixed"], meta["expected"]["live"]))
        report["fixtures"][name] = meta
    args.output.write_bytes(buffer)
    args.output.with_suffix(".json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"{len(fixtures)} fixtures, {INPUT_BYTES} input bytes and four output bytes per decision")


if __name__ == "__main__":
    main()
