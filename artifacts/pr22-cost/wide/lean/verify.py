"""Build the standalone Lean package and compare its shared fixtures with integer arithmetic."""

import json
import shutil
import subprocess
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parent
MASS_LIMIT = ((1 << 53) - 1) // ((1 << 19) - 1)


def digits(value, shift):
    high, low = divmod(abs(value), 1 << shift)
    return (-high, -low) if value < 0 else (high, low)


def activation_parts(runs, shift):
    pairs = [digits(run["activation"], shift) for run in runs]
    mass = [sum(run["count"] * abs(pair[j]) for run, pair in zip(runs, pairs)) for j in (0, 1)]
    return pairs, mass


def reference(fixture):
    runs = fixture["runs"]
    width = fixture["width"]
    weight_shift = fixture["weightShift"]
    assert 8192 < width <= 18944 and width % 16 == 0
    assert all(run["count"] > 0 for run in runs)
    assert sum(run["count"] for run in runs) <= width
    for name, bits in (("weight", 38), ("activation", 52)):
        values = [abs(run[name]) for run in runs if run[name]]
        if values:
            assert min(values).bit_length() == 8 and max(values).bit_length() <= bits
        assert all(value % (1 << max(0, value.bit_length() - 8)) == 0 for value in values)
    max_weight = max((abs(run["weight"]) for run in runs), default=0)
    assert weight_shift == max(0, max_weight.bit_length() - 19)

    weights = [digits(run["weight"], weight_shift) for run in runs]
    assert all(abs(value) < 1 << 19 for pair in weights for value in pair)
    cuts = []
    for shift in range(27):
        acts, mass = activation_parts(runs, shift)
        if max(mass) <= MASS_LIMIT and all(abs(value) < 1 << 26 for pair in acts for value in pair):
            cuts.append(shift)

    chosen = cuts[0] if cuts else None
    if chosen != fixture["expectedShift"]:
        raise ValueError(f"{fixture['name']} selects {chosen}")
    shift = chosen if chosen is not None else 26
    acts, mass = activation_parts(runs, shift)
    dots = [sum(run["count"] * w[i] * x[j] for run, w, x in zip(runs, weights, acts))
            for i in (0, 1) for j in (0, 1)]
    hh, hl, lh, ll = dots
    high = hh << weight_shift
    inner = high + lh
    shifted = inner << shift
    cross = hl << weight_shift
    joined = shifted + cross
    steps = [high, inner, shifted, cross, joined, joined + ll]
    dot = sum(run["count"] * run["weight"] * run["activation"] for run in runs)
    if steps[-1] != dot:
        raise ValueError(f"{fixture['name']} reconstruction differs from the direct dot")
    return {"name": fixture["name"], "shift": chosen, "cuts": cuts, "mass": mass,
            "digitDots": dots, "mixSteps": steps, "dot": dot}


def main():
    with tempfile.TemporaryDirectory(prefix="pr22-wide-") as temp:
        work = Path(temp)
        shutil.copytree(ROOT / "WideDigits", work / "WideDigits")
        for name in ("WideDigits.lean", "lakefile.toml", "lean-toolchain", "Audit.lean", "Replay.lean"):
            shutil.copy2(ROOT / name, work / name)
        subprocess.run(["lean", "--version"], cwd=work, check=True)
        subprocess.run(["lake", "--wfail", "build", "WideDigits"], cwd=work, check=True)
        lean = ["lake", "env", "lean", "-DwarningAsError=true"]
        subprocess.run([*lean, "Audit.lean"], cwd=work, check=True)
        source = ROOT / "fixtures.json"
        output = work / "replayed.json"
        subprocess.run([*lean, "--run", "Replay.lean", source, output], cwd=work, check=True)
        expected = [reference(fixture) for fixture in json.loads(source.read_text())]
        if json.loads(output.read_text()) != expected:
            raise ValueError("Lean and Python fixture results differ")
        for row in expected:
            print(f"{row['name']}  shift={row['shift']}  mass={row['mass']}  dot={row['dot']}")
        print(f"Python integer comparison matched all {len(expected)} Lean rows")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
