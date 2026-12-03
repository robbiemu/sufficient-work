#!/usr/bin/env python3
"""Locate graph-context failure with one fixed CUDA add and no Digits workload."""

import argparse
from datetime import datetime, timezone
from hashlib import sha256
import inspect
import json
import os
from pathlib import Path
import subprocess
import sys
from zipfile import ZIP_DEFLATED, ZipFile


MODES = ("eager", "wrapper", "wrapper-pinned", "direct-pinned")


def mark(*words):
    print(*words, flush=True)


def add_replay_control(torch, device, replay, left, right, output):
    for value in (3, 7):
        left.fill_(value)
        output.fill_(-1)
        replay()
        if device.type == "cuda":
            torch.cuda.synchronize(device)
        expected = torch.full(left.shape, value + 2, dtype=torch.float32)
        if not torch.equal(output.cpu(), expected):
            raise ArithmeticError(f"wrong result after changing the input to {value}")
    mark("TWO_REPLAYS_MATCH")


def trace_wrapper(entry):
    source, first = inspect.getsourcelines(entry)

    def trace(frame, event, arg):
        if frame.f_code is not entry.__code__:
            return None
        if event == "line":
            line = source[frame.f_lineno - first].strip()
            mark("ENTER_STEP", frame.f_lineno, line)
        return trace

    return trace


def worker(mode):
    import torch

    torch.set_num_threads(1)
    device = torch.device("cpu" if mode == "cpu" else "cuda:0")
    if mode != "cpu":
        if torch.cuda.device_count() != 1 or not torch.cuda.get_device_name(device).startswith("NVIDIA A100"):
            raise RuntimeError("the probe expects exactly one NVIDIA A100")
        mark("RUNTIME", torch.__version__, torch.version.cuda, torch.cuda.get_device_name(device))
        mark("WRAPPER_ENTRY_SHA", sha256(inspect.getsource(torch.cuda.graph.__enter__).encode()).hexdigest())

    left = torch.full((64,), 1, dtype=torch.float32, device=device)
    right = torch.full_like(left, 2)
    output = torch.empty_like(left)

    def add():
        torch.add(left, right, out=output)

    if mode == "cpu":
        add_replay_control(torch, device, add, left, right, output)
        return

    main_stream = torch.cuda.current_stream(device)
    side = torch.cuda.Stream(device=device)
    side.wait_stream(main_stream)
    with torch.cuda.stream(side):
        for _ in range(3):
            add()
    main_stream.wait_stream(side)
    torch.cuda.synchronize(device)
    if not torch.equal(output.cpu(), torch.full(left.shape, 3, dtype=torch.float32)):
        raise ArithmeticError("warmup did not compute the expected output")
    mark("WARMUP_MATCH")

    if mode == "eager":
        add_replay_control(torch, device, add, left, right, output)
        return

    if mode.endswith("-pinned"):
        scratch = torch.empty(64, dtype=torch.float32, pin_memory=True)
        scratch.fill_(1)
        del scratch
        mark("PINNED_BLOCK_RELEASED")

    graph = torch.cuda.CUDAGraph()
    if mode.startswith("wrapper"):
        context = torch.cuda.graph(graph, stream=side)
        mark("WRAPPER_ENTER")
        sys.settrace(trace_wrapper(torch.cuda.graph.__enter__))
        try:
            with context:
                sys.settrace(None)
                mark("RECORD_ENTERED")
                add()
        finally:
            sys.settrace(None)
    else:
        with torch.cuda.stream(side):
            mark("DIRECT_BEGIN")
            graph.capture_begin(capture_error_mode="global")
            mark("RECORD_ENTERED")
            add()
            mark("DIRECT_END")
            graph.capture_end()
    torch.cuda.synchronize(device)
    mark("CAPTURE_COMPLETE")
    add_replay_control(torch, device, graph.replay, left, right, output)
    os._exit(0)


def run_cases(output, archive, receipt):
    for target in (output, archive, receipt):
        if target.exists():
            raise FileExistsError(target)
    output.mkdir()
    statuses = []
    for mode in MODES:
        log = output / f"{mode}.log"
        with log.open("xb") as capture:
            try:
                run = subprocess.run([sys.executable, "-u", "-X", "faulthandler", __file__, "--worker", mode],
                                     stdout=capture, stderr=subprocess.STDOUT, timeout=35)
                status = run.returncode
            except subprocess.TimeoutExpired:
                status = 124
        lines = log.read_text(errors="replace").splitlines()
        if status == 0 and "TWO_REPLAYS_MATCH" not in lines:
            raise ArithmeticError(f"{mode} exited without a replay check")
        statuses.append(dict(mode=mode, exit=status, last_marks=lines[-8:]))
        if mode == "eager" and status != 0:
            break

    summary = output / "summary.json"
    summary.write_text(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                                       probe_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                                       cases=statuses), indent=2) + "\n")
    manifest = {}
    with ZipFile(archive, "x", ZIP_DEFLATED) as package:
        for path in sorted(output.iterdir()):
            data = path.read_bytes()
            manifest[path.name] = dict(bytes=len(data), sha256=sha256(data).hexdigest())
            package.writestr(path.name, data)
        package.writestr("manifest.json", json.dumps(manifest, indent=2) + "\n")
    with receipt.open("x") as handle:
        handle.write(f"GRAPH_CONTEXT_EXPORT {sha256(archive.read_bytes()).hexdigest()}\n")
        for status in statuses:
            handle.write(f"{status['mode']} exit={status['exit']}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", choices=("cpu", *MODES))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    if args.worker:
        worker(args.worker)
    elif args.output and args.archive and args.receipt:
        run_cases(args.output, args.archive, args.receipt)
    else:
        parser.error("supply --worker or --output, --archive and --receipt")


if __name__ == "__main__":
    main()
