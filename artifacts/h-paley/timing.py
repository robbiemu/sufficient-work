"""Single CPU timing for the fixed workload in singletons.md, no model calls."""
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
import sys
import tempfile
import time

SOURCE = "9f60d3f6ffafe5f42f7d6b143bd91386854cae0644a62e44050d10c8be9dc7b3"
EXPECTED = {
    "31": "83e9fd93bdbd40acadfceb2bd87b53a498ce072176d8927bdc9fba4c6bae0da6",
    "127 sample": "657ff0e9704e30ac6021633be2cc808304a93b9595b17cb046b4c6731e62b082",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def guard():
    free = int(re.search(r"^MemAvailable:\s+(\d+) kB$",
                         Path("/proc/meminfo").read_text(), re.MULTILINE)[1])
    load = float(Path("/proc/loadavg").read_text().split()[0])
    pressure = float(re.search(r"^full avg10=(\S+)",
                               Path("/proc/pressure/memory").read_text(), re.MULTILINE)[1])

    def activity():
        return tuple(map(int, subprocess.check_output(
            ["nvidia-smi", "--query-gpu=utilization.gpu,utilization.memory",
             "--format=csv,noheader,nounits"], text=True, timeout=4).strip().split(",")))

    def ticks():
        return list(map(int, Path("/proc/stat").read_text().splitlines()[0].split()[1:9]))

    start = ticks()
    compute0, memory0 = activity()
    time.sleep(0.5)
    compute1, memory1 = activity()
    changes = [b-a for a, b in zip(start, ticks())]
    idle = changes[3]/sum(changes)
    cpu_wait = float(re.search(r"^some avg10=(\S+)",
                               Path("/proc/pressure/cpu").read_text(), re.MULTILINE)[1])
    fields = [free, load, pressure, cpu_wait, round(idle, 5),
              compute0, memory0, compute1, memory1]
    # Only a single SCHED_IDLE CPU task. Require two quiet memory samples,
    # idle CPU capacity and no reported CPU or memory pressure.
    if not (free >= 24*1024**2 and 0 <= load < 2 and pressure == cpu_wait == 0
            and idle >= 0.90 and 0 <= compute0 <= 100 and 0 <= compute1 <= 100
            and memory0 == memory1 == 0 and os.sched_getscheduler(0) == os.SCHED_IDLE):
        print("deferred", fields, file=sys.stderr)
        raise SystemExit(75)
    return fields


def run(source, spark):
    if sha(source) != SOURCE:
        raise ValueError("unexpected source")
    os.environ.update(CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    guards = []

    def check():
        if spark:
            guards.append(guard())

    if spark:
        import resource
        resource.setrlimit(resource.RLIMIT_AS, (512 << 20, 512 << 20))
        os.nice(19)
        os.sched_setscheduler(0, os.SCHED_IDLE, os.sched_param(0))
    check()
    flags = ["-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic"]
    record = dict(source=SOURCE, output=EXPECTED, system=platform.system(),
                  cpu=platform.machine(), python=platform.python_version(),
                  compiler=subprocess.check_output(["c++", "--version"], text=True,
                                                   timeout=5).splitlines()[0],
                  flags=flags, start_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    with tempfile.TemporaryDirectory(prefix="paley-bench-") as tmp:
        root = Path(tmp)
        cpp, exe = root / "singletons.cpp", root / "singletons"
        cpp.write_bytes(source)
        subprocess.run(["c++", *flags, str(cpp), "-o", str(exe)], check=True, timeout=20,
                       env={**os.environ, "TMPDIR": tmp})
        samples = []
        for args in ("31",) + ("127 sample",)*4:
            check()
            start = time.perf_counter_ns()
            out = subprocess.check_output([str(exe), *args.split()], timeout=10)
            elapsed = time.perf_counter_ns() - start
            if sha(out) != EXPECTED[args]:
                raise ArithmeticError("workload disagreement")
            if args != "31":
                samples.append(elapsed)
        check()
        record.update(binary=sha(exe.read_bytes()), warmup_ns=samples[0],
                      measured_ns=samples[1:], median_ns=statistics.median(samples[1:]),
                      spark_guards=guards)
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    if sys.argv[1:] == ["--spark-stdin"]:
        run(sys.stdin.buffer.read(), True)
    elif not sys.argv[1:]:
        run(Path(__file__).with_name("singletons.cpp").read_bytes(), False)
    else:
        raise SystemExit("usage: timing.py [--spark-stdin]")
