"""Run the pinned successive-token serving comparisons on one GPU."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent


def load_protocols():
    frozen = json.loads((HERE / "protocol.json").read_bytes())
    pins = json.loads((HERE / "replay-pins.json").read_bytes())
    replay = {
        **frozen,
        "mixed_baseline": pins["mixed_baseline"],
        "sources_sha256": frozen["sources_sha256"] | pins["sources_sha256"],
    }
    return frozen, replay


def check_sources(protocol):
    for name, digest in protocol["sources_sha256"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"source differs from the replay protocol at {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("capture", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--job", action="append", help="run only the named job")
    args = parser.parse_args()
    _, protocol = load_protocols()
    if sha256((args.capture / "manifest.json").read_bytes()).hexdigest() != protocol["capture_sha256"]:
        raise ValueError("capture differs from the frozen serving protocol")
    check_sources(protocol)
    jobs = {job["id"]: job for job in protocol["jobs"]}
    args.output.mkdir(parents=True, exist_ok=True)
    for name in args.job or list(jobs):
        job = jobs[name]
        cmd = [sys.executable, "-B", str(HERE / "decode.py"), str(args.checkpoint), str(args.capture),
               "--prefix", str(job["prefix"]), "--steps", str(job["steps"]),
               "--warmup", str(protocol["warmup"]), "--execution", job["execution"],
               "--feedback", job["feedback"], "--arms", *job["arms"]]
        for prompts in job["prompts"]:
            cmd.extend(("--prompt", *prompts))
        if "mixed" in job["arms"]:
            cmd.extend(("--compact-layers", *map(str, protocol["compact_layers"]),
                        "--mixed-baseline", protocol["mixed_baseline"]))
        receipt = args.output / f"{name}.jsonl"
        temporary = receipt.with_suffix(".part")
        print(f"Running {name}", flush=True)
        with temporary.open("w", encoding="utf-8") as output:
            subprocess.run(cmd, stdout=output, check=True)
        temporary.replace(receipt)


if __name__ == "__main__":
    main()
