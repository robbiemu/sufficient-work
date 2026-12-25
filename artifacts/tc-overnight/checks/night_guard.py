"""Fail closed on unknown load. Only check local Linux telemetry on the measurement host."""
import argparse
import datetime
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time


def run_query(fields):
    return subprocess.check_output(
        ["nvidia-smi", "--query-" + fields, "--format=csv,noheader,nounits"],
        text=True, timeout=5,
    ).strip()


def parse(mem, load, psi, gpu):
    m, = re.findall(r"^MemAvailable:\s+([0-9]+)\s+kB$", mem, re.MULTILINE)
    pressure, = re.findall(r"^full avg10=(\S+)\s", psi, re.MULTILINE)
    l = load.split()[0]
    if not re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", l) or not re.fullmatch(r"[0-9]+", gpu):
        raise ValueError("invalid load or GPU reading")
    return dict(available_kib=int(m), load1=float(l), full_avg10=pressure, gpu_pct=int(gpu))


def enough(fields):
    return (fields["available_kib"] >= 20971520 and fields["gpu_pct"] < 15
            and fields["load1"] < 4 and fields["full_avg10"] == "0.00")


def stamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def check():
    entry = {"utc": stamp()}
    try:
        entry.update(parse(Path("/proc/meminfo").read_text(), Path("/proc/loadavg").read_text(),
                           Path("/proc/pressure/memory").read_text(), run_query("gpu=utilization.gpu")))
        tasks = run_query("compute-apps=process_name,used_memory")
        # Log named service processes and memory only. Never log their arguments.
        entry["compute_count"] = len(tasks.splitlines())
        entry["services"] = [row for row in tasks.splitlines() if row.startswith("VLLM::")]
        entry["pass"] = enough(entry)
        deadline = int(os.environ["JOB_STOP_UTC"])
        if time.time() >= deadline:
            entry["pass"] = False
            entry["deadline"] = True
    except (ValueError, IndexError, KeyError, OSError, subprocess.SubprocessError) as exc:
        entry["pass"] = False
        entry["error"] = type(exc).__name__
    print("guard " + json.dumps(entry, sort_keys=True), file=sys.stderr, flush=True)
    if not entry["pass"]:
        raise SystemExit(75)


last = float("-inf")


def poll(force=False):
    global last
    if force or time.monotonic() - last > 30:
        check()
        last = time.monotonic()


def self_test():
    def probe(mem="20971520", gpu="14", load="3.99", pressure="0.00"):
        try:
            return enough(parse("MemAvailable: " + mem + " kB\n", load + " 1 1",
                                "some avg10=0.20\nfull avg10=" + pressure + " avg60=0.20\n", gpu))
        except (ValueError, IndexError):
            return False
    assert probe()
    for kw in [dict(mem="20971519"), dict(mem=""), dict(load="4"), dict(gpu="15"),
               dict(gpu="[N/A]"), dict(gpu="0\n0"), dict(pressure="0.01"),
               dict(pressure="0.001"), dict(pressure=""), dict(load="N/A")]:
        assert not probe(**kw)
    print("resource boundaries and malformed telemetry passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    if parser.parse_args().self_test:
        self_test()
    else:
        check()
