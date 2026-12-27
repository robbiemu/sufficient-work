"""Export numerical wrapper records only. No process names or unfiltered logs."""
from decimal import Decimal
from pathlib import Path
import json
import re


def timestamp(path):
    value = Decimal(path.read_text().strip()) * 1_000_000_000
    assert value == int(value)
    return int(value)


def summary(log):
    name = log.name
    assert re.fullmatch("[a-z0-9_]+", name)
    begin = timestamp(log/"start")
    end = timestamp(log/"end")
    rc = int((log/"code").read_text())
    result = dict(name=name, start_ns=begin, end_ns=end, elapsed_ns=end-begin, code=rc)
    checks = []
    for line in (log/"err").read_text().splitlines():
        if line.startswith("guard "):
            row = json.loads(line[6:])
            safe = {key:row[key] for key in ("pass","gpu_pct","full_avg10","available_kib","load1","utc")
                    if key in row}
            assert type(safe["pass"]) is bool
            assert re.fullmatch(r"[-+:0-9T]+", safe["utc"])
            for k in ("gpu_pct","full_avg10","available_kib","load1"):
                if k in safe:
                    assert re.fullmatch(r"[0-9.]+", str(safe[k]))
            checks.append(safe)
    result["checks"] = checks
    measured = []
    for line in (log/"out").read_text().splitlines():
        if re.fullmatch(r"(previous|paired|verified) (qwen7?|pythia) ((prior|refresh) )?[0-9. ]+", line):
            measured.append(line)
    if measured:
        result["clocks"] = measured
    return result


def collect():
    runs = sorted((summary(log) for log in Path("logs").iterdir()
                  if log.is_dir() and (log/"code").exists()), key=lambda x:x["start_ns"])
    assert all(a["end_ns"] < b["start_ns"] for a,b in zip(runs,runs[1:]))
    return runs


if __name__ == "__main__":
    print(json.dumps(collect(),sort_keys=True,separators=(",",":")))
