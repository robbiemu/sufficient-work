"""Verify a native recapture against the published histories and stage it for exact replay."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import BadZipFile

from verify_captures import file_hash, verify_case


VOLATILE = {"elapsed_seconds", "mlx_peak_active_bytes"}
PACKET = Path(__file__).resolve().parents[1]


def read_object(data, label):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"{label} repeats field {key!r}")
            result[key] = value
        return result

    value = json.loads(data, object_pairs_hook=unique)
    if not isinstance(value, dict):
        raise ValueError(f"{label} must be a JSON object")
    return value


def compare_fields(actual, expected, label, volatile=()):
    changed = actual.keys() ^ expected.keys()
    for key in (actual.keys() & expected.keys()) - set(volatile):
        # JSON distinguishes booleans, integers and floats that Python compares as equal.
        if json.dumps(actual[key], sort_keys=True, allow_nan=False) != json.dumps(expected[key], sort_keys=True):
            changed.add(key)
    if changed:
        raise ValueError(f"{label} differs in {', '.join(sorted(changed))}")


def copy_archive(source, target):
    # A filesystem clone shares storage until either copy is written. A hard link would
    # let an in-place write to a recapture change an already verified stage.
    option = {"darwin": "-c", "linux": "--reflink=always"}.get(sys.platform)
    cp = shutil.which("cp")
    if cp and option:
        result = subprocess.run([cp, option, source.resolve(strict=True), target], stderr=subprocess.DEVNULL)
        if result.returncode == 0:
            return
    shutil.copyfile(source, target)


def stage_case(capture, target, packet, spec, input_sha):
    model, case = spec["model_key"], spec["id"]
    history = Path(model) / f"{spec['workload']}-{spec['nominal_context']}"
    source = capture / "raw" / history
    published = (packet / "capture-manifests/raw" / history / "manifest.json").read_bytes()
    expected = read_object(published, f"published {case}")
    regenerated = (source / "manifest.json").read_bytes()
    actual = read_object(regenerated, case)
    compare_fields(actual, expected, case, VOLATILE)
    seconds, peak = actual["elapsed_seconds"], actual["mlx_peak_active_bytes"]
    if (type(seconds) not in (int, float) or not 0 <= seconds < float("inf")
            or type(peak) is not int or peak < 0):
        raise ValueError(f"{case} has invalid elapsed_seconds or mlx_peak_active_bytes")

    layers = range(expected["layers"])
    archives = {f"layer_{i:02d}.npz" for i in layers}
    if ({p.name for p in source.glob("*.npz")} != archives or expected["layer_file_sha256"].keys() != archives
            or expected["operand_sha256_le_u16"].keys() != {str(i) for i in layers}):
        raise ValueError(f"{case} has a different layer inventory")

    pins = target / "models" / model / "pinned.json"
    if not pins.exists():
        regenerated_pins = (capture / "models" / model / "pinned.json").read_bytes()
        reference_pins = (packet / "models" / f"{model}.json").read_bytes()
        compare_fields(read_object(regenerated_pins, model), read_object(reference_pins, model), f"{model} pins")
        pins.parent.mkdir(parents=True)
        pins.write_bytes(regenerated_pins)

    inputs = target / "inputs" / history
    inputs.mkdir(parents=True)
    input_spec = (capture / "inputs" / history / "input.json").read_bytes()
    compare_fields(read_object(input_spec, case), spec, f"{case} input.json")
    (inputs / "input.json").write_bytes(input_spec)
    shutil.copyfile(capture / "inputs" / history / "prefill.npy", inputs / "prefill.npy")

    raw = target / "raw" / history
    raw.mkdir(parents=True)
    (raw / "manifest.json").write_bytes(published)
    shutil.copyfile(source / "token_ids.npy", raw / "token_ids.npy")
    for archive in sorted(archives):
        copy_archive(source / archive, raw / archive)
    # The existing exhaustive verifier now reads the staged files against published
    # hashes, including both the archive SHA-256 and the actual Q/K/V words and positions.
    try:
        verify_case(target, spec, input_sha)
    except (AssertionError, ValueError, EOFError, BadZipFile) as error:
        # The original verifier uses assertions. Identify a damaged file on failure
        # without charging every successful stage for a second pass over the archives.
        files = [(inputs / "prefill.npy", spec["prefill_npy_sha256"]),
                 (raw / "token_ids.npy", expected["token_file_sha256"])]
        files.extend((raw / name, digest) for name, digest in expected["layer_file_sha256"].items())
        for path, digest in files:
            if file_hash(path) != digest:
                raise ValueError(f"{case} {path.name} differs from its published SHA-256") from error
        raise ValueError(f"{case} failed the published input, token or layer checks") from error

    observations = target / "regenerated-manifests" / history
    observations.mkdir(parents=True)
    (observations / "manifest.json").write_bytes(regenerated)
    print(f"Verified {case} ({len(archives)} layer archives)", flush=True)


def stage(capture, output, case_ids=(), packet=PACKET):
    if not __debug__:
        raise ValueError("run without -O to enable the published capture checks")
    capture = capture.resolve(strict=True)
    output = output.parent.resolve() / output.name
    if output.is_symlink() or output.exists():
        raise ValueError(f"stage already exists: {output}")
    if output.is_relative_to(capture) or capture.is_relative_to(output):
        raise ValueError("capture and stage must be separate, non-nested directories")

    input_manifest = (capture / "inputs/manifest.json").read_bytes()
    if input_manifest != (packet / "inputs.json").read_bytes():
        raise ValueError("regenerated inputs/manifest.json differs from published inputs.json")
    input_sha = sha256(input_manifest).hexdigest()
    specs = {spec["id"]: spec for spec in json.loads(input_manifest)["cases"]}
    if len(set(case_ids)) != len(case_ids) or set(case_ids) - specs.keys():
        raise ValueError(f"choose distinct published case IDs from {', '.join(specs)}")
    if not case_ids:
        expected = {Path(s["model_key"]) / f"{s['workload']}-{s['nominal_context']}" for s in specs.values()}
        raw = capture / "raw"
        present = {p.parent.relative_to(raw) for p in raw.glob("*/*/manifest.json")}
        if present != expected:
            raise ValueError(f"full recapture history inventory differs: {sorted(map(str, present ^ expected))}")

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{output.name}-", dir=output.parent) as temporary:
        target = Path(temporary) / "capture"
        (target / "inputs").mkdir(parents=True)
        (target / "inputs/manifest.json").write_bytes(input_manifest)
        for case in case_ids or specs:
            stage_case(capture, target, packet, specs[case], input_sha)
        if output.is_symlink() or output.exists():
            raise ValueError(f"stage already exists: {output}")
        target.rename(output)
    print(f"Staged {len(case_ids or specs)} verified histories in {output}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path, help="native capture root with raw, inputs and model pins")
    parser.add_argument("output", type=Path, help="new stage directory outside the native capture")
    parser.add_argument("--case", action="append", default=[], help="published history ID (repeatable, default: all)")
    args = parser.parse_args()
    try:
        stage(args.capture, args.output, args.case)
    except (OSError, ValueError, EOFError, BadZipFile) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
