"""Run only the small, local checks. No captures, model dependencies or builds."""

import argparse
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
H1 = """
adaptive_check alignment_check anchored_rows_check area_check barrier_check cap_check catalogue_check
check_cofactors check_majority check_robust check_score circuit_check common_column_check compact_check
conditional_grams_check contrast_check crt_check cube_check cube_switch dense_probe disperser_check entropy_check
excess_check exhaustive factor_codes_check fibers_check field_check fingerprint_check fingerprint_seed_check
finite_grams_check flat_check flats_check fourth_slots_check frequency_check grids_check group_recovery_check half_check
hidden_check hidden_tree_check hitting_boundary hitting_check identity_check joint_gram_check lift_check line_signs
moments_check moore_check nested_check outliers_check overlap_two_check pair_check panel_repair_check panels_check parallel_check
parallel_cross partition_check permutations_check pivot_check pivot_class_check poly_check polynomial_grid_check
powers_check powers_stress probe_barrier probe_checks product_reduction_check rank2_boundary_check rank2_check
rectangular_check replay round_checks round_composition_check row_catalogues_check scalar_adaptive_check separation
scope_check sidon_check sign_case slices_check sparse_check sparse_trade spectral_check spectral_irregular spread_check
switch_check tensor_check tensor_power_check three_walsh_check trade_check tree_check tree_sparse_check
triangular_check tuples_check unanchored_check walk_replay
""".split()
RECEIPTS = ("k/check_telemetry", "h2/verify", "h2/independent", "h2/sensitivity",
            "h2/exposure", "h2/verify_shifts")
SEEDS = (104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661, 308081)


def expect(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label} expected {expected!r}, got {actual!r}")


def check_verdicts(banks):
    """The archived verifier reports scientific failures with exit status zero."""
    expect(set(banks), {"mlp", "attention"}, "H2 banks")
    comparisons = {"plain"} | {f"{n}/{s}" for n in (2, 3) for s in SEEDS}
    for bank, data in banks.items():
        mlp = bank == "mlp"
        expect(data["passed"], mlp, bank)
        costs = data["costs"]
        expect(costs["brackets"], [2, 3], bank + " budgets")
        expect(costs["distinct_masks"], 15 if mlp else 8, bank + " masks")
        expect((costs["dyadic_crest"], costs["plain_crest"]), (True, True), bank + " crests")
        for budget in ("2", "3"):
            expect(costs["trials"][budget]["search_crest_pass"], 9, bank + " winner crests")
        expect(set(data["cells"]), {"4/code", "4/prose", "12/code", "12/prose"}, bank + " cells")
        for key, cell in data["cells"].items():
            label = f"{bank} {key}"
            parents = 637 if key.endswith("/code") else 576
            expect((cell["parents"], cell["tokens"]), (parents, 12 * parents), label + " size")
            expect(cell["passed"], mlp, label)
            absolute = ["NMSE", "p99", "tokens"] if not mlp and key.startswith("12/") else []
            expect(cell["failed_absolute"], absolute, label + " absolute failures")
            expect(set(cell["paired"]), comparisons, label + " comparators")
            # Every attention comparison fails the parent gate. Some also fail SSE.
            sse = {"12/code": (104729, 206369), "4/prose": (181081, 308081)}.get(key, ())
            extra = {f"{n}/{s}" for n in (2, 3) for s in sse}
            for arm, pair in cell["paired"].items():
                failures = ["SSE", "parents"] if arm in extra else ["parents"]
                expect(pair["failed"], [] if mlp else failures, f"{label} vs {arm}")


def check_mask_counts(output):
    # The independent fixed-point replay exposes only a text report. Bind each
    # summary to its bank and reject missing, repeated or reordered blocks.
    rows = [line for line in output.splitlines()
            if " plain ms " in line or line.startswith("all-gate distinct masks")]
    expect([line.split(" plain ms ")[0] for line in rows], [
        "mlp", "all-gate distinct masks 15 of 15 dyadic and plain cells 4 4",
        "attention", "all-gate distinct masks 0 of 8 dyadic and plain cells 0 0",
    ], "H2 independent mask counts")


def run(name, cwd, numpy=False):
    path = HERE / (name + ".py")
    cmd = [sys.executable, "-B", str(path)]
    if name == "h1/round_composition_check":
        cmd.append(str(HERE / "h1" / "round_checks.py"))
    if name == "h2/verify":
        cmd.append("--json")
    if name == "k/check_telemetry" and numpy:
        cmd.append("--numpy")
    result = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        print(f"Failed {name}.py", file=sys.stderr, flush=True)
        sys.stderr.buffer.write(result.stdout)
        raise SystemExit(1)
    if name == "h2/verify":
        check_verdicts(json.loads(result.stdout)["banks"])
    if name == "h2/independent":
        check_mask_counts(result.stdout.decode())
    print(f"Passed {name}.py", flush=True)


if __name__ == "__main__":
    if sys.version_info < (3, 11) or not __debug__:
        raise SystemExit("Run with Python 3.11 or newer and assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipts-only", action="store_true", help="skip the finite H1 checks")
    parser.add_argument("--numpy", action="store_true", help="also run the K NumPy unpacker")
    args = parser.parse_args()
    for name in RECEIPTS:
        run(name, ROOT, args.numpy)
    checks = [] if args.receipts_only else H1
    for name in checks:
        run("h1/" + name, HERE / "h1")
    print(f"Passed {len(RECEIPTS)} receipt checks and {len(checks)} finite H1 checks.")
