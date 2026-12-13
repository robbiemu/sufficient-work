"""Check the integration from a checkout. See REPRODUCE.md for the live replays."""
from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STUDY = HERE.parent / "li-k-search"
PAID = HERE.parent / "rolling-pilots/length-scaled-regions/paid-query"
SPLIT = HERE / "split-audit"
QWEN = HERE / "qwen-audit"
EVIDENCE = HERE / "evidence"
ARCHIVE = HERE / "archive/b2b8b29"
HISTORICAL = "c398e5f9860423c34c5cc6a64fb593a90325b1e81c88a7456f3006dbb0da4724"
sys.path.insert(0, str(SPLIT))
from native_ledger import CASES, read
from plot import figure
from tables import render


def run(script, *args, cwd=ROOT):
    command = [sys.executable, "-B", str(script), *map(str, args)]
    result = subprocess.run(command, cwd=cwd, stdout=subprocess.PIPE)
    if result.returncode:
        if script == STUDY / "verify_deposit.py" and result.stdout:
            print(json.loads(result.stdout)["failures"][:5], file=sys.stderr)
        else:
            sys.stderr.buffer.write(result.stdout[-2000:])
        result.check_returncode()
    return result.stdout


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_files(manifest, base=ROOT):
    names = set()
    for row in manifest.read_text().splitlines():
        expected, name = row.split("  ", 1)
        path = (base / name).resolve()
        assert name not in names and path.is_relative_to(base), name
        assert digest(path) == expected, path
        names.add(name)
    return names


def deposit():
    frozen = ARCHIVE / "DEPOSIT-SHA256SUMS"
    assert digest(frozen) == HISTORICAL
    # Keep the original order, line endings and digests. Redirect exactly two paths.
    body = frozen.read_bytes()
    for original, name in [
        ("catalog/investigation.json", "catalog.json"),
        ("investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md", "K.md.snapshot"),
    ]:
        copy = ARCHIVE / name
        old = f"{digest(copy)}  {original}\n".encode()
        assert body.count(old) == 1, original
        body = body.replace(old, f"{digest(copy)}  {copy.relative_to(ROOT).as_posix()}\n".encode())
    assert body == (STUDY / frozen.name).read_bytes(), "unexpected change to original deposit paths or hashes"
    result = json.loads(run(STUDY / "verify_deposit.py", "--json"))
    assert not result["failures"], result["failures"][:3]
    assert len(result["manifests"]) == 120 and result["verified_entries"] == 5285
    assert len(check_files(HERE / "li-math/revision.sha256")) == 7
    assert len(check_files(QWEN / "unit-revision.sha256")) == 15
    assert len(check_files(QWEN / "joint-revision.sha256")) == 9
    print("Checked the original deposit, both archived map inputs and the new review revisions.")


def check_table(file, name, generated):
    start, end = f"<!-- {name} -->\n", f"\n<!-- /{name} -->"
    text = file.read_text()
    assert text.count(start) == text.count(end) == 1, (file, name)
    assert text.split(start)[1].split(end)[0] == generated, (file, name)


def portable(numerical):
    run(PAID / "verify.py", *([] if numerical else ["--report-only"]))
    run(HERE / "li-math/independent.py")
    original = STUDY / "review/round-integration"
    for script, receipt in (("check.py", "receipt.json"), ("native_word_check.py", "native-word-receipt.json")):
        assert run(original / script) == (original / receipt).read_bytes(), receipt
    assert run(QWEN / "cold_tail.py", cwd=STUDY) == (QWEN / "cold_tail.json").read_bytes()
    check_table(HERE / "qwen.md", "routes", run(QWEN / "routes.py").decode().rstrip())
    print("Checked paid-query receipts, mathematical examples and all twelve Qwen comparisons.")
    if numerical:
        run(QWEN / "audit.py", cwd=STUDY)
        run(QWEN / "reissue.py", cwd=STUDY)
        assert run(QWEN / "cross.py", cwd=STUDY) == (QWEN / "cross.json").read_bytes()
        run(QWEN / "unit-check.py", cwd=STUDY)
        assert run(QWEN / "joint_tests.py") == (QWEN / "joint.json").read_bytes()
        run(QWEN / "joint-check.py")
        print("Checked CPU fixtures, 245,760 FP32 words and both properties of all 1,920 head outputs.")


def panel(raw, nested, live):
    names = {c + ".json.gz" for c in [*CASES, "six-separate"]}
    assert check_files(EVIDENCE / "SHA256SUMS", EVIDENCE) == names
    assert {p.name for p in EVIDENCE.glob("*.json*")} == names
    counts = dict(primary=0, redraws=0, packets=0, dense=0)
    for case in CASES:
        report = read(EVIDENCE / f"{case}.json")
        assert report["case"] == case and report["zlib"] == "1.3.1"
        counts["primary"] += report["primary"]["calls"]
        counts["dense"] += report["primary"]["dense"]
        counts["packets"] += len(report["split_packets"])
        counts["redraws"] += sum(len(s["rows"]) for k, s in report["schedules"].items() if k != "0")
    assert counts == dict(primary=3456, redraws=2304, packets=412, dense=14), counts
    run(SPLIT / "native_ledger.py", EVIDENCE, "--redraws")
    run(SPLIT / "split-check.py")
    run(SPLIT / "carried-check.py", *(["--nested", nested] if nested else []))
    for name, lines in render(EVIDENCE).items():
        check_table(HERE / "packing.md", name, "\n".join(lines))
    assert figure(read(EVIDENCE / "pg19-65536.json")) == (HERE / "fallback.svg").read_text()
    print("Checked 15 fixture calls, 5,760 SmolLM3 receipts, 412 publications, three tables and the fallback figure.")
    if raw:
        run(SPLIT / "native_packets.py", raw, "--nested", nested, "--receipts", EVIDENCE)
        run(SPLIT / "split-probe.py", raw)
        print("Rebuilt all 412 split packets and checked rank extents, 66 reached trials and 48 carried vectors.")
    if live:
        for name in sorted(names):
            file = live / name.removesuffix(".gz")
            assert file.is_file() and read(file) == read(EVIDENCE / name), name
        print("All freshly generated histories and their aggregate agree with the deposited receipts.")


def main():
    if not __debug__:
        raise SystemExit("Enable assertions for the checks.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--numerical", action="store_true", help="add NumPy fixtures and Qwen word checks")
    parser.add_argument("--raw", type=Path, help="directory of six authenticated SmolLM3 captures")
    parser.add_argument("--nested", type=Path, help="directory of the separate carried capture")
    parser.add_argument("--live", type=Path, help="complete uncompressed output from split_pack_walk.py --redraws")
    args = parser.parse_args()
    if bool(args.raw) != bool(args.nested):
        parser.error("supply --raw and --nested together")
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    deposit()
    portable(args.numerical)
    panel(args.raw and args.raw.resolve(), args.nested and args.nested.resolve(), args.live)
    print("Integrated comparison checks passed.")


if __name__ == "__main__":
    main()
