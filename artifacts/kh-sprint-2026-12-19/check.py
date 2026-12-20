"""Run only the small, local checks. No captures, model dependencies or builds."""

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
sidon_check sign_case slices_check sparse_check sparse_trade spectral_check spectral_irregular spread_check
switch_check tensor_check tensor_power_check three_walsh_check trade_check tree_check tree_sparse_check
triangular_check tuples_check unanchored_check walk_replay
""".split()
RECEIPTS = ("k/check_pairs", "h2/verify", "h2/independent", "h2/sensitivity", "h2/verify_shifts")


def run(name, cwd):
    path = HERE / (name + ".py")
    cmd = [sys.executable, "-B", str(path)]
    if name == "h1/round_composition_check":
        cmd.append(str(HERE / "h1" / "round_checks.py"))
    result = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        print(f"Failed {name}.py", file=sys.stderr, flush=True)
        sys.stderr.buffer.write(result.stdout)
        raise SystemExit(1)
    print(f"Passed {name}.py", flush=True)


if __name__ == "__main__":
    if sys.version_info < (3, 11) or not __debug__:
        raise SystemExit("Run with Python 3.11 or newer and assertions enabled.")
    for name in RECEIPTS:
        run(name, ROOT)
    for name in H1:
        run("h1/" + name, HERE / "h1")
    print(f"Passed {len(RECEIPTS)} receipt checks and {len(H1)} finite H1 checks.")
