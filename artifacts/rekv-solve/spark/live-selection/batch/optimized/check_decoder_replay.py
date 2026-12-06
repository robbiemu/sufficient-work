"""Validate both native CPU orders on the local fifth panel and replay the shorter one."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
import gzip
from io import StringIO
import json
from pathlib import Path
from struct import unpack
from subprocess import run
import sys
from tempfile import TemporaryDirectory

from verify_fixtures import HERE, orders, pack_order, snapshot

import numpy as np
from report_access import charge
import swap_replay

ARM = "A_batch8"
PIN = "9a19b473459e51d2e44a5476bf21ff7375a3c276f83d9f378b0c29a008c811c6"
REFERENCE = HERE.parents[3] / "directional/resident/fifth/checked-0-0.jsonl.gz"


def native_order(executable, packet_path, result_path, decision, expected):
    packet_path.write_bytes(decision + pack_order(expected))
    result = run([str(executable), str(packet_path), str(result_path)], capture_output=True, check=True)
    data = result_path.read_bytes()
    if data != decision + pack_order(expected):
        raise AssertionError(f"{executable.name}: native proposal differs from Python")
    if json.loads(result.stdout)["changed_expectations"] != 0:
        raise AssertionError(f"{executable.name}: native expectation check failed")
    return np.array(unpack("<16I", data[280:])[:len(expected)], dtype=int)


def replay(args, scratch):
    decoded = swap_replay.decode_live
    original = swap_replay.proposal
    pending = None
    decisions = 0

    def track(packet, mass, distance, scale):
        nonlocal pending
        if pending is not None:
            raise AssertionError("unused proposal packet")
        pending = (packet, mass, distance, scale)
        return decoded(packet, mass, distance, scale)

    def select(ids, gain, need):
        nonlocal pending, decisions
        packet, mass, distance, scale = pending
        pending = None
        decision = packet + snapshot(packet, need+.05, mass, distance, scale) + pack_order(ids)
        full, short = orders(ids, gain, need)
        fixture, output = scratch / "decision.bin", scratch / "result.bin"
        native_order(args.full, fixture, output, decision, full)
        order = native_order(args.short, fixture, output, decision, short)
        decisions += 1
        return order

    saved_args = sys.argv
    sys.argv = [sys.argv[0], str(args.panel), "--manifest", PIN, "--profile", "0/0",
                "--prices", str(args.prices), "--freeze", "swap-freeze.json", "--methods", ARM,
                "--batch-orders", "--exact-files", "--reuse-moments"]
    swap_replay.decode_live, swap_replay.proposal = track, select
    try:
        with redirect_stdout(StringIO()) as stdout:
            swap_replay.main()
    finally:
        sys.argv = saved_args
        swap_replay.decode_live, swap_replay.proposal = decoded, original
    if pending is not None:
        raise AssertionError("unused final proposal packet")
    return list(map(json.loads, stdout.getvalue().splitlines())), decisions


def verify(rows, decisions):
    with gzip.open(REFERENCE, "rt") as reference:
        ref = list(map(json.loads, reference))
    if len(rows) != len(ref) or len(rows) != 64 or decisions != 46:
        raise AssertionError("unexpected fifth-panel coverage")
    for actual, expected in zip(rows, ref):
        index = expected["i"]
        for key in ("i", "id", "sha", "common"):
            if actual[key] != expected[key]:
                raise AssertionError(f"{index}: {key} differs from the frozen receipt")
        for key in ("commands", "completion", "file_reads", "live_decisions", "pol"):
            if actual[key].get(ARM) != expected[key].get(ARM):
                raise AssertionError(f"{index}: {key} differs from the frozen receipt")
        if actual["pol"][ARM][6] > .05:
            raise AssertionError(f"{index}: output certificate exceeds the error cap")
    return {
        "capture_pin": PIN,
        "groups": len(rows),
        "live_decisions": decisions,
        "full_cpu_oracle_disagreements": 0,
        "two_tail_cpu_oracle_disagreements": 0,
        "two_tail_native_replay_receipt_disagreements": 0,
        "raw_page_bytes": sum(row["file_reads"][ARM]["raw_bytes"] for row in rows),
        "coefficient_bytes": sum(row["file_reads"][ARM]["coefficient_bytes"] for row in rows),
        "charged_bytes": sum(charge(row, ARM, commands=True, spill=False) for row in rows),
        "maximum_certificate": max(row["pol"][ARM][6] for row in rows),
    }


def main():
    cli = ArgumentParser(description=__doc__)
    for name in ("panel", "prices", "full", "short"):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    args.full, args.short = args.full.resolve(), args.short.resolve()
    with TemporaryDirectory(prefix="rekv-native-replay.") as work:
        rows, decisions = replay(args, Path(work))
    print(json.dumps(verify(rows, decisions), indent=2))


if __name__ == "__main__":
    main()
