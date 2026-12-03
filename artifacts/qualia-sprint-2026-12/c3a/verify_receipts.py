"""Check the saved C3a timing samples and charged-refinement decision."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent


for scope in ("coarse", "fine"):
    base = ROOT / scope
    gpu = json.loads((base / "a100.json").read_text())
    cpu = json.loads((base / "cpu.json").read_text())
    summary = (
        json.loads((base / "a100-verified.json").read_text())
        if scope == "coarse"
        else gpu
    )
    cpu_reference = base / ("cpu-verified.json" if scope == "coarse" else "cpu.json")
    assert summary["cpu_reference_sha256"] == sha256(cpu_reference.read_bytes()).hexdigest()
    if scope == "coarse":
        for side in ("cpu", "a100"):
            certified = json.loads((base / f"{side}-verified.json").read_text())
            assert certified["report_sha256"] == sha256((base / f"{side}.json").read_bytes()).hexdigest()
    assert gpu["input_bf16_sha256"] == cpu["input_bf16_sha256"] == "edfc6893477f7fa0246253488ae0e0c9c2a29f94585735717f3cef3797685cf5"
    for observed, reference, reported in zip(gpu["cases"], cpu["cases"], summary["cases"], strict=True):
        assert observed["audit"] == reference["audit"]
        assert observed["decision"] == reference["decision"] == reported["decision"]
        assert len(observed["rounds"]) == 20
        for arm, phases in reported["phase_ms"].items():
            for phase, intervals in phases.items():
                times = [row["ms"][arm][phase] for row in observed["rounds"]]
                np.testing.assert_allclose(np.quantile(times, [.5, .95]),
                                           [intervals["p50_ms"], intervals["p95_ms"]], rtol=0, atol=1e-12)
        if scope == "coarse":
            assert observed["decision"]["winner"] == 5
            assert observed["decision"]["reread_bf16_bytes"] == 0
        else:
            decision = observed["decision"]
            assert (decision["winner"], decision["refined_cells"], decision["contenders"]) == (75, 20, 102)
            assert decision["fallback_read_bf16_bytes"] == gpu["input_bf16_bytes"] == 11_206_656
            assert observed["lowest_exact_p50_arm"] == "exact_eight_rows"
            assert all(row["ms"]["exact_eight_rows"]["total_ms"] < row["ms"]["striped_moments"]["total_ms"]
                       for row in observed["rounds"])
    print(scope, "matched both CPU state receipts and all 40 timed rounds")
