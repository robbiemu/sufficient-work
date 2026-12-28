"""Check replay.md offline. No job, SSH session or GPU query is launched."""
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


def main():
    text = Path(__file__).with_name("replay.md").read_text()
    blocks = re.findall(r"~~~(?:sh|bash)\n([\s\S]+?)~~~", text)
    assert len(blocks) == 9
    for block in blocks:
        subprocess.run(["bash", "-n"], input=block, text=True, check=True, timeout=5)
    guard, = re.findall(r"(?ms)^run_tc_checked\(\) \{.*?^\}", text)
    # Only the function is exercised. Simulate procfs, the GPU query, and nice.
    body = r"""
set -euo pipefail
nvidia-smi() {
    if [[ "$1" == --query-gpu=* ]]; then
        [[ "$GPU" != error ]] || return 1
        echo "$GPU"
    else
        [[ "$PROCESS" == ok ]] || return 1
    fi
}
nice() {
    [[ "$*" == "-n 15 timeout -k 3 1 true" ]] || return 1
    echo would_run
}
""" + guard.replace("/proc/", "./proc/") + "\nrun_tc_checked 1 true\n"
    base = dict(mem="20971520", gpu="14", load="3.99",
                pressure="full avg10=0.00 avg60=0.00", process="ok")
    allow = [{}, dict(mem="29895984", gpu="0", load="1.32"),
             dict(mem="29929676", gpu="0", load="1.34")]
    defer = [
        dict(mem="20971519"), dict(mem=""), dict(mem="broken"),
        dict(gpu="15"), dict(gpu="[N/A]"), dict(gpu="error"),
        dict(gpu=""), dict(gpu="0\n10"),
        dict(load="4.00"), dict(load=""), dict(load="No"), dict(load="1.2A"),
        dict(pressure="full avg10=0.001 avg60=0.00"),
        dict(pressure="full avg10=0.01 avg60=0.00"), dict(pressure=""),
        dict(process="error"),
    ]
    with TemporaryDirectory() as tmp:
        proc = Path(tmp) / "proc"
        (proc / "pressure").mkdir(parents=True)
        for cases, expected in [(allow, (0, "would_run\n")), (defer, (75, ""))]:
            for fields in cases:
                case = base | fields
                (proc / "meminfo").write_text(f"MemAvailable: {case['mem']} kB\n")
                (proc / "loadavg").write_text(case["load"] + " 1.0 1.0\n")
                (proc / "pressure/memory").write_text(case["pressure"] + "\n")
                env = dict(PATH=os.environ["PATH"], GPU=case["gpu"], PROCESS=case["process"])
                result = subprocess.run(["bash"], input=body, env=env, cwd=tmp,
                                        text=True, capture_output=True, timeout=5)
                assert (result.returncode, result.stdout) == expected, (fields, result)
    print(f"Syntax passed for {len(blocks)} shell blocks. Simulated guard allowed "
          f"{len(allow)} cases and deferred {len(defer)}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
