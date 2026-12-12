"""Check the current research deposit's manifests without replaying experiments.

Run this file from any directory. Paths in the original manifests retain their
published base: most use the repository root; the listed manifests use their
own directory. Archived manifests are preserved evidence of earlier revisions,
not instructions to validate those old paths against today's files.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


DEPOSIT = Path(__file__).resolve().parent
REPO = DEPOSIT.parents[2]

LOCAL_MANIFESTS = {
    "append-fine/SHA256SUMS",
    "append-fine/dependencies.sha256",
    "append-fine/policy.sha256",
    "review/append-fine/design.sha256",
    "finer-cap/SHA256SUMS",
    "finer-cap/dependencies.sha256",
    "finer-cap/policy.sha256",
    "finer-cap/evidence.sha256",
    "finer-cap/audit-dependencies.sha256",
    "seal-boundary/SHA256SUMS",
    "seal-boundary/dependencies.sha256",
    "seal-boundary/policy.sha256",
    "seal-boundary/capture.sha256",
    "seal-boundary/evidence.sha256",
    "aggregate-mass/SHA256SUMS",
    "aggregate-mass/additional-dependencies.sha256",
    "aggregate-mass/inputs.sha256",
    "aggregate-mass/primary-evidence.sha256",
    "aggregate-mass/primary-policy.sha256",
    "aggregate-mass/registration.sha256",
    "aggregate-mass/sensitivity-evidence.sha256",
    "aggregate-mass/sensitivity-policy.sha256",
    "aggregate-mass/sensitivity-registration.sha256",
    "decode-workload/SHA256SUMS",
    "decode-workload/audit-inputs.sha256",
    "decode-workload/capture.sha256",
    "decode-workload/dependencies.sha256",
    "decode-workload/evidence.sha256",
    "decode-workload/policy.sha256",
    "alternatives/SHA256SUMS",
    "projection/SHA256SUMS",
    "native-screen/SHA256SUMS",
    "robust-order/SHA256SUMS",
    "review/monotone/SHA256SUMS",
    "review/projection/SHA256SUMS",
    "review/native-screen/SHA256SUMS",
    "review/robust-order/SHA256SUMS",
    "review/local-envelope/SHA256SUMS",
    "review/heldout-capture/SHA256SUMS",
    "review/heldout-reader/SHA256SUMS",
    "review/aggregate-mass/SHA256SUMS",
    "review/code-capture/SHA256SUMS",
    "review/final-synthesis/range-scope/SHA256SUMS",
    "small-scratch/registration.sha256",
    "small-scratch/SHA256SUMS",
    "small-scratch/dependencies.sha256",
    "small-scratch/policy.sha256",
    "small-scratch/primary-evidence.sha256",
}

# These four original author references name the source capture before it was
# copied, byte for byte, into the repository. The independent review also pins
# the repository paths directly. No other absolute input is silently remapped.
CAPTURE_ALIASES = {
    "/workspace/scratch/d99cd688fb75/native-qwen3-screen/" + name:
    DEPOSIT / "native-screen" / "capture" / name
    for name in ("manifest.json", "layer-00.npz", "layer-13.npz", "layer-27.npz")
}

HISTORICAL_MANIFESTS = {
    "review/adaptive-history/first-reviewed-author.sha256",
}


def is_manifest(path: Path) -> bool:
    return path.name.endswith("SHA256SUMS") or path.suffix == ".sha256"


def archived(path: Path) -> bool:
    parts = path.relative_to(DEPOSIT).parts
    return ("/".join(parts) in HISTORICAL_MANIFESTS or "archive" in parts
            or "original" in parts or path.name.startswith("original-"))


def digest(path: Path) -> str:
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def check() -> dict:
    checked = []
    failures = []
    aliases = []
    historical = []
    for manifest in sorted(DEPOSIT.rglob("*")):
        if not manifest.is_file() or not is_manifest(manifest):
            continue
        label = manifest.relative_to(DEPOSIT).as_posix()
        if archived(manifest):
            historical.append(label)
            continue
        base = manifest.parent if label in LOCAL_MANIFESTS else REPO
        entries = 0
        for number, line in enumerate(manifest.read_text().splitlines(), 1):
            if not line.strip():
                continue
            try:
                expected, name = line.split(None, 1)
                if len(expected) != 64 or any(c not in "0123456789abcdef" for c in expected):
                    raise ValueError("invalid SHA-256")
                name = name.removeprefix("*")
                source = Path(name)
                if source.is_absolute():
                    if name not in CAPTURE_ALIASES:
                        raise ValueError("unmapped absolute input path")
                    source = CAPTURE_ALIASES[name]
                    aliases.append({"manifest": label, "original": name,
                                    "repository_path": source.relative_to(REPO).as_posix()})
                else:
                    source = base / source
                source = source.resolve()
                if not source.is_relative_to(REPO):
                    raise ValueError("input escapes the repository")
                if digest(source) != expected:
                    raise ValueError("hash mismatch")
                entries += 1
            except (OSError, ValueError) as error:
                failures.append({"manifest": label, "line": number, "error": str(error)})
        checked.append({"manifest": label, "verified_entries": entries,
                        "base": "manifest directory" if label in LOCAL_MANIFESTS else "repository root"})
    return {"manifests": checked, "verified_entries": sum(r["verified_entries"] for r in checked),
            "capture_path_aliases": aliases, "historical_manifests": historical,
            "failures": failures}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="print the detailed manifest report")
    args = parser.parse_args()
    report = check()
    if args.json:
        print(json.dumps(report, sort_keys=True, indent=2))
    else:
        print(f"Verified {report['verified_entries']} entries in {len(report['manifests'])} current manifests.")
        print(f"Resolved {len(report['capture_path_aliases'])} preserved capture paths to identical repository inputs.")
        print(f"Retained {len(report['historical_manifests'])} historical manifests as archived evidence.")
        for failure in report["failures"]:
            print(f"FAIL {failure['manifest']}:{failure['line']}: {failure['error']}")
        print("This checks deposited bytes; it does not prove the theorems or repeat decoder runs.")
    return bool(report["failures"])


if __name__ == "__main__":
    raise SystemExit(main())
