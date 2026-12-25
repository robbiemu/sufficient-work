"""Run named, offline checks from a local copy. Never opens a model or contacts a host."""
import argparse
import difflib
import math
import re
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parents[1]
LEAN = "t/pilot t/cutorder shared/lean shared/word shared/cyclic shared/positive".split()
FIXTURES = {
    "t/theory": """
    check_direction_cap check_edit_angles check_trace depth direction_general direction_shells minimax multi_cut normalized normalized_query
    optional_bound pilot_cover pilot_degree pilot_direction pilot_kendall pilot_projection
    pilot_rank pilot_six pilot_swap prehead signal test_cut_order test_layer_math test_query_sweep""",
    "shared/theory": """
    binary_source bounded_bits certify_planes certify_same_middle certify_spectra
    check_attainment check_axes check_bit_allocation check_circles check_columns check_cuts
    check_exact_faces check_forced_budgets check_forest check_gaussian check_matrix_threshold check_missing_budgets check_moment_budgets check_nearest check_nearest_cells check_one_bit_moments check_positive_fixed
    check_positive_small check_positive_uniform check_pricing check_rays check_rectangular_rate
    check_routing_count check_same_order check_scalar_rate check_signed_forest check_tight_routing check_segments check_shape_rate check_shared
    check_side_index check_source_moments check_source_rank check_unequal_planes
    check_vector_closure check_weighted_planes critical_paths one_bit_source positive_vectors
    replay_shared_vector scale_graph verify""",
    "t": """
    development_stops test_advice test_any_radius test_chunks test_current test_deploy test_exact
    test_explanation test_extend_simplex test_flush test_four test_four_advice test_gram test_layers test_mixture test_paths test_reports
    test_resume test_selection_cell test_simplex_pilot test_timing""",
    "shared": """
    test_bank_query test_cover test_deficiency test_fixed_loss test_fusion test_information test_linear_rank test_low_bits test_measurement test_obstruction test_price_tree test_private
    test_shear test_sketch test_stack_point test_wire""",
}
REPORTS = {
    "selection": "t/selection.py", "provenance": "t/provenance.py",
    "layers": "t/layer_report.py", "layer-summary": "t/profile_summary.py reports/layers.json",
    "explanation": "t/explanation.py", "mixture": "t/mix_report.py",
    "timing": "t/timing.py", "four": "t/four_report.py", "paths": "t/four_profile.py",
    "path-time": "t/bench_paths.py reports/path-clock.json",
    "radius": "t/any_radius.py", "cells": "t/selection_cell.py",
    "boundary": "t/simplex_boundary.py",
    "simplex": "t/simplex_pilot.py", "extended": "t/extend_simplex.py",
    "direction-transfer": "t/direction_transfer.py", "edit-angles": "t/edit_angles.py",
    "census": "shared/census.py", "rates": "shared/rates.py",
    "pack": "shared/pack_study.py", "midpoint": "shared/mid_report.py",
    "shear": "shared/shear_report.py", "private": "shared/private_report.py",
    "worker": "checks/worker_report.py", "resource": "checks/resource_report.py",
    "wire": "shared/wire_report.py", "linear": "shared/linear_report.py", "fusion": "shared/fusion_report.py",
    "transfer": "shared/transfer_report.py", "support": "shared/support_report.py",
}


def hashes(path, base, complete=False):
    names = set()
    for line in path.read_text().splitlines():
        wanted, name = line.split("  ", 1)
        if name in names or Path(name).is_absolute() or ".." in Path(name).parts:
            raise ValueError("invalid relative path in "+str(path))
        names.add(name)
        file = base/name
        if not file.is_file() or file.is_symlink():
            raise ValueError("missing regular file "+str(file))
        with file.open("rb") as handle:
            h = sha256()
            for block in iter(lambda: handle.read(1048576), b""):
                h.update(block)
        if h.hexdigest() != wanted:
            raise ValueError("hash mismatch "+str(file))
    if complete:
        found = {p.relative_to(base).as_posix() for p in base.rglob("*") if p.is_file()
                 and p != path and "__pycache__" not in p.parts and ".lake" not in p.parts}
        if found != names:
            raise ValueError("unlisted or absent files "+str(sorted(names ^ found)[:10]))
    print("hashes", path.relative_to(PROJECT), len(names), flush=True)


def check(argv, dst, *, cwd=ROOT, lean=False):
    out = subprocess.check_output([sys.executable, "-B", *argv], cwd=cwd)
    reference = (cwd/dst).read_bytes()
    if argv in (["test_resume.py"], ["test_flush.py"]):
        # The temporary journal hashes include timings. Both programs validate
        # their data, corrupt one fixture and require the reader to reject it.
        marker, _, out = out.partition(b"\n")
        if not re.fullmatch(b"checkpoint 680c465887be [a-f0-9]{64}", marker):
            raise ValueError("wrong checkpoint or malformed journal digest")
    if argv == ["test_advice.py"]:
        marker, _, out = out.partition(b"\n")
        tag, idx, size, seconds, digest = marker.split()
        if not (tag == b"private_advice" and idx == b"3" and size == b"544"
                and math.isfinite(float(seconds)) and float(seconds) >= 0
                and digest == sha256((cwd/"night_advice.py").read_bytes()).hexdigest().encode()):
            raise ValueError("wrong private advice metadata")
    if argv == ["test_current.py"]:
        # The retained transcript records the two summaries. Verify every variable clock too.
        rows = out.splitlines(keepends=True)
        if len(rows) != 34:
            raise ValueError("expected 16 repeat clocks and one summary per mode")
        for base, mode in ((0, b"full"), (17, b"head")):
            clocks = [line.split() for line in rows[base:base+16]]
            if len({c[1] for c in clocks}) != 1:
                raise ValueError("mixed task keys on resume")
            for verb, key, which, value in clocks:
                if not (verb == b"repeat_query" and re.fullmatch(b"[a-f0-9]{12}", key)
                        and which == mode and math.isfinite(float(value)) and float(value) >= 0):
                    raise ValueError("malformed simulated repeated query")
        print("verified 32 variable repeat clocks", flush=True)
        out = rows[16]+rows[33]
    if argv == ["test_four.py"]:
        rows = out.splitlines(keepends=True)
        verb, key, which, seconds = rows[0].split()
        tape, ix, n = rows[1].split()
        if not (verb == b"repeat_query" and re.fullmatch(b"[0-9a-f]{12}", key)
                and which == b"head" and math.isfinite(float(seconds)) and float(seconds) >= 0
                and tape == b"private_tape" and ix == b"0" and int(n) > 0):
            raise ValueError("missing synthetic repeat or tape metadata")
        print("verified secondary replay clock and retained size", flush=True)
        out = b"".join(rows[2:])
    if lean:
        # Architecture text in lean --version may differ. The revision is checked separately.
        if not out.startswith(b"Lean (version 4.36.0,") or b"611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9" not in out.splitlines()[0]:
            raise ValueError("unexpected Lean version")
        out = out.partition(b"\n")[2]
        reference = reference.partition(b"\n")[2]
    if out != reference:
        lines = difflib.unified_diff(reference.decode().splitlines(), out.decode().splitlines(),
                                     fromfile=str(dst), tofile="replay", n=1)
        for i, line in enumerate(lines):
            if i >= 12:
                break
            print(line[:220])
        raise ValueError("transcript mismatch for "+str(dst))
    print("matched", (cwd/dst).relative_to(PROJECT), flush=True)


def uniform():
    calc = """from pilot_kendall import hinge_table, comb, F
h = hinge_table(64,505,32,61)[61]
n = comb(64,32)
r = F(h,13*n)
assert r < F(1,20)
print('uniform32', h, n, r, f'{float(r):.10f}')
"""
    check(["-c", calc], "uniform32.txt", cwd=ROOT/"t/theory")


def pilot(name):
    source = ROOT/"t/theory"/(name+".cpp")
    with tempfile.TemporaryDirectory(prefix="sw-pilot-") as work:
        prog = str(Path(work)/"pilot")
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O2",
                        "-Wall", "-Wextra", str(source), "-o", prog], check=True)
        if subprocess.check_output([prog]) != source.with_suffix(".txt").read_bytes():
            raise ValueError("pilot transcript mismatch")
    print("matched", source.with_suffix(".txt").relative_to(PROJECT), flush=True)


def suite(name):
    if name == "hashes":
        hashes(ROOT/"SHA256SUMS", ROOT, True)
        hashes(ROOT/"checks/base-files.sha256", PROJECT)
        hashes(ROOT/"checks/publication.sha256", PROJECT)
    elif name == "lean":
        for part in LEAN:
            here = ROOT/part
            hashes(here/"SHA256SUMS", here)
            check(["verify.py"], "verification.txt", cwd=here, lean=True)
    elif name in ("theory", "controls"):
        if name == "controls":
            subprocess.run([sys.executable, "-B", "checks/night_guard.py", "--self-test"],
                           cwd=ROOT, check=True)
            with tempfile.TemporaryDirectory(prefix="sw-stage-") as temp:
                subprocess.run([sys.executable, "-B", "checks/stage.py", "--destination",
                                str(Path(temp)/"inputs")], cwd=ROOT, check=True)
        for part, scripts in FIXTURES.items():
            if (name == "theory") != part.endswith("theory"):
                continue
            for script in scripts.split():
                check([script+".py"], script+".txt", cwd=ROOT/part)
        if name == "theory":
            hashes(ROOT/"shared/theory/SIGNEDSUMS", ROOT/"shared/theory")
            here = ROOT/"shared/theory/partial"
            for manifest in ("SHA256SUMS", "BLOCKSUMS", "WIDTHSUMS"):
                hashes(here/manifest, here)
            for script, dest in (("check", "replay"), ("block", "block"), ("widths", "widths")):
                check([script+".py"], dest+".txt", cwd=here)
            uniform()
            pilot("pilot_global")
            pilot("pilot_residual")
    elif name == "reviews":
        subprocess.run([sys.executable, "-B", str(ROOT/"checks/evidence.py"), "--transcripts"],
                       cwd=ROOT, check=True)
    elif name == "studies":
        for report, cmd in REPORTS.items():
            check(cmd.split(), "reports/"+report+".json")
    else:
        raise ValueError(name)


def main():
    if not __debug__:
        raise ValueError("run with assertions enabled")
    names = ("hashes", "lean", "theory", "controls", "studies", "reviews")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=(*names, "all"), nargs="+")
    args = parser.parse_args()
    for t in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS",
              "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "LEAN_NUM_THREADS"):
        os.environ[t] = "1"
    os.environ.update(PYTHONDONTWRITEBYTECODE="1", HF_HUB_OFFLINE="1",
                      TRANSFORMERS_OFFLINE="1", CUDA_VISIBLE_DEVICES="")
    local = [str(ROOT/f) for f in ("t", "shared", "checks")]
    os.environ["PYTHONPATH"] = os.pathsep.join(local+([os.environ["PYTHONPATH"]]
                                     if os.environ.get("PYTHONPATH") else []))
    for name in (names if "all" in args.suite else args.suite):
        suite(name)


if __name__ == "__main__":
    main()
