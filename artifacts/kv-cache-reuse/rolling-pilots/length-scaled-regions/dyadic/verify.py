"""Check the deposit, run synthetic fixtures and optionally replay the two interiors."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import os
import subprocess
import sys
import tempfile

PACK = Path(__file__).resolve().parent
EVIDENCE = PACK/"evidence"


def validate_files():
    rows = (PACK/"SHA256SUMS").read_text().splitlines()
    seen = set()
    for row in rows:
        token, name = row.split("  ", 1)
        path = PACK/name
        assert name not in seen and path.is_file() and path.resolve().is_relative_to(PACK)
        assert sha256(path.read_bytes()).hexdigest() == token, name
        seen.add(name)
    print("verified", len(seen), "files", flush=True)


def reviewed_revisions():
    walk = PACK/"review/walk"
    for name, token in json.loads((walk/"revision.json").read_bytes())["sha256"].items():
        assert sha256((walk/name).read_bytes()).hexdigest() == token, name
    old = json.loads((PACK/"review/reader/wide_proof.json").read_bytes())
    fresh = json.loads((EVIDENCE/"wide_proof.json").read_bytes())
    old["sha256"]["aggregate.py"] = sha256((PACK/"aggregate.py").read_bytes()).hexdigest()
    assert old == fresh
    print("verified reviewed sources and wide-dot revision", flush=True)


def dense_records():
    from aggregate import CASES, stream

    audit = json.loads((EVIDENCE/"dense-words.json").read_bytes())
    exits = iter(audit["exits"])
    count = 0
    for case in (*CASES, "nested"):
        n = 1152 if case == "nested" else 384
        for item in stream(EVIDENCE/"walk", f"{case}-0-{n}").splitlines():
            row = json.loads(item)
            if row["issued"]:
                continue
            dense = next(exits)
            assert dense["case"] == case
            for key in ("nominal", "visible", "offset", "output_sha256"):
                assert row[key] == dense[key]
            assert dense["bits"] == row["visible"].bit_length()+24
            assert len(bytes.fromhex(dense["coefficients_sha256"])) == 32
            count += 1
    assert next(exits, None) is None and count == audit["calls"] == 14
    assert audit["dense_words"] == 512*count
    print("matched", audit["dense_words"], "dense FP32 words by digest across", count, "calls", flush=True)


def execute(script, *args, capture=False, quiet=False, timeout=180):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    result = subprocess.run([sys.executable, "-B", PACK/script, *args],
                            env=env, timeout=timeout, check=True,
                            stdout=subprocess.PIPE if capture else (subprocess.DEVNULL if quiet else None))
    return json.loads(result.stdout) if capture else None


def fixtures(large=False):
    checks = (("check_gaps", "checks"), ("check_split", "synthetic"), ("check_reader", "reader-checks"),
              ("check_terminal", "arithmetic-checks"), ("check_ordinary", "ordinary-checks"),
              ("check_publication", "publication-checks"))
    for name, archive in checks:
        args = ["--large-tie"] if name == "check_terminal" and large else []
        actual = execute(name+".py", *args, capture=True)
        stored = json.loads((EVIDENCE/(archive+".json")).read_bytes())
        if name == "check_terminal" and not large:
            del stored["rounding_witness"]
        if name == "check_reader":
            # Two diagnostic dense norms involve the host's BLAS. All output
            # hashes, stops and traffic are still compared exactly.
            for kind in ("exact_only", "terminal"):
                err = actual[kind].pop("max_error")
                expected = stored[kind].pop("max_error")
                assert abs(err - expected) < 1.e-17, (kind, err, expected)
        assert actual == stored, name
        print("verified", name, *args, flush=True)
    execute("review/criterion/boundary.py", PACK, "--check", quiet=True)
    print("verified retained-range boundary", flush=True)
    mass = execute("review/criterion-mass/fixtures.py", PACK, capture=True)
    assert mass == json.loads((PACK/"review/criterion-mass/fixtures.json").read_bytes())
    print("verified K3 saturation and late recovery fixtures", flush=True)


def scheduled():
    result = execute("review/growth/ledger.py", PACK, capture=True)
    assert result["concatenated_sha256"] == "09e59c54bfd14258768c043eced4278f7f23869c2bf0b9ac133a47936de6807f"
    print("verified 24 scheduled receipts", flush=True)


def interiors(raw, library):
    with tempfile.TemporaryDirectory(prefix="dyadic-") as folder:
        args = [raw, folder, "--mpfr", library, "--offsets", "127", "255"]
        execute("replay_paid.py", *args, timeout=420)
        execute("mass_walk.py", *args, timeout=420)
        for offset in (127, 255):
            main = f"pg19-65536-{offset}.json"
            extra = f"pg19-65536-65536-{offset}-mass.json"
            for target, source in ((main, EVIDENCE/main), (extra, EVIDENCE/"mass"/extra)):
                assert json.loads((Path(folder)/target).read_bytes()) == json.loads(source.read_bytes()), target
        print("verified both detailed paired receipts and both K3 continuations", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("verification requires Python assertions")
    p = ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--report-only", action="store_true", help="standard library, no input captures")
    mode.add_argument("--fixtures-only", action="store_true", help="synthetic checks and scheduled ledger")
    p.add_argument("--large-tie", action="store_true", help="add the 131072-row dense midpoint witness")
    p.add_argument("--raw", type=Path, help="also replay the two PG-19 interiors on the pinned backend")
    p.add_argument("--mpfr", type=Path, help="library from review/grants/weights.c")
    args = p.parse_args()
    if bool(args.raw) != bool(args.mpfr):
        p.error("--raw and --mpfr are required together")
    if args.report_only and (args.large_tie or args.raw):
        p.error("--report-only does not run numerical checks")
    if not args.fixtures_only:
        validate_files()
        execute("aggregate.py")
        execute("aggregate_mass.py")
        execute("aggregate_source.py")
        execute("aggregate_prefetch.py")
        execute("check_repeats.py")
        execute("tables.py", "--check")
        execute("p95.py", "--check")
        dense_records()
        reviewed_revisions()
        mass = execute("review/criterion-mass/audit.py", PACK, capture=True)
        assert mass == json.loads((PACK/"review/criterion-mass/receipt.json").read_bytes())
        print("verified independent K3 and 412-event publication audit", flush=True)
        prefetch = execute("review/prefetch/check.py", capture=True)
        assert prefetch == json.loads((PACK/"review/prefetch/receipt.json").read_bytes())
        print("verified lookahead accounting against independent set reconstruction", flush=True)
        for audit in ("review/walk/audit.py", "review/walk/source.py"):
            execute(audit, quiet=True)
            print("verified", audit, flush=True)
    scheduled()
    if not args.report_only:
        fixtures(args.large_tie)
    if args.raw:
        interiors(args.raw, args.mpfr)
