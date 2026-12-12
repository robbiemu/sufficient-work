"""Check the paid-query deposit. Execute from the repository root with assertions."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

P = Path(__file__).resolve().parent
E = P/"evidence"
D = P.parent/"dyadic"


def manifest(path, folder):
    lines = path.read_text().splitlines()
    for row in lines:
        want, rel = row.split("  ", 1)
        f = folder/rel
        assert sha256(f.read_bytes()).hexdigest() == want, f
    return len(lines)


def check():
    count = manifest(P/"SHA256SUMS", P)
    old = manifest(D/"SHA256SUMS", D)
    assert manifest(P/"review/short/inputs.sha256", P) == 9
    proof = (P/"proof.md").read_text()
    before = proof.replace(
        "Writer randomization may change the tree and the exact access count. Only the construction cost bound uses expectation.",
        "Writer randomization affects construction cost only.")
    assert sha256(before.encode()).hexdigest() == "39517db063308e6bad58977c816927baf8311d1eb38080e87b0c5b3365f70004"
    assert sha256(proof.encode()).hexdigest() == "ee6e6fbf8010fa8510e5ae33eb4bf0cf2eddf46edada0f32b6122ebc322ff188"
    print("Verified manifest entries", count, "and", old, "parent entries", flush=True)
    for r in json.loads((E/"tree.json").read_bytes()):
        n, q = r["n"], r["query"]
        assert q["directory_B"]+q["index_B"]+q["native_B"] == q["paid_B"] <= q["unstaged_B"]
        assert r["dense_B"] == 512*n and q["query_bits"] == 0
        assert q["ranges"] == sum(x["calls"] for x in r["heads"])
        assert max(map(float, r["relative_error"])) < .036
    for r in json.loads((E/"native-tree.json").read_bytes())["results"]:
        assert r["query"]["paid_B"] == sum(r["backing"].values())
        assert r["query"]["ranges"] == sum(x["calls"] for x in r["heads"])
        assert r["query"]["native_B"] == r["dense_B"] == r["visible"]*512
        assert max(r["realized_rms_upper"]) < .036
    launch("report.py")
    launch("packed_report.py")
    launch("review/layout/check.py")
    launch("exhibits.py", "--check")


def launch(name, *args, expected=None):
    env = dict(os.environ, PYTHONPATH=str(P), OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    result = subprocess.run([sys.executable, "-B", str(P/name), *map(str, args)], env=env,
                            check=True, stdout=subprocess.PIPE if expected else None)
    if expected:
        assert result.stdout == (P/expected).read_bytes(), name


def fixtures():
    launch("check_tree.py")
    launch("check_dictionary.py")
    launch("check_precision.py")
    launch("check_split_packed.py")
    launch("review/geometry/geometry.py")
    launch("review/numerics/edges.py", expected="review/numerics/edges.json")
    launch("review/criterion/check.py", P)
    launch("review/tree/check.py")
    launch("review/short/check.py")
    launch("review/short/witness.py")
    launch("check_packed.py")
    launch("review/layout/wire.py")
    launch("review/layout/snapshot.py")


def native(raw, mpfr, nested):
    launch("native_tree.py", raw, mpfr)
    launch("review/paper/check.py", raw)
    if nested:
        launch("review/layout/wire.py", "--raw", raw, "--nested", nested, "--evidence", E)
        launch("review/layout/spot.py", "--raw", raw, "--nested", nested, "--mpfr", mpfr, "--evidence", E)
    with TemporaryDirectory() as folder:
        out = Path(folder)
        for case, path in (("pg19-16384", raw), ("ruler-16384", raw), ("nested", nested)):
            if path is None:
                continue
            suffix = ["--case", case, "--start", 127, "--end", 128]
            for method in ("oracle", "short", "redraw", "redraw-packed"):
                if method == "oracle":
                    launch("oracle16.py", path, mpfr, out, *suffix)
                    name = case
                elif method == "short":
                    launch("short_walk.py", path, out, *suffix)
                    name = case
                else:
                    extra = ["--packed"] if method == "redraw-packed" else []
                    launch("redraw.py", path, mpfr, out, *suffix, "--draw", 1, *extra)
                    name = case+"-1"
                actual = (out/(name+"-127-128.jsonl")).read_bytes()
                archive = gzip.decompress((E/method/(name+".jsonl.gz")).read_bytes())
                assert actual == archive.splitlines(keepends=True)[127], (case, method)
            launch("pack_walk.py", path, out, "--case", case)
            expected = json.loads(gzip.decompress((E/f"packed/{case}.json.gz").read_bytes()))
            expected["live"] = [row for row in expected["live"] if row["offset"] in (0, 127, 255, 383)]
            actual = json.loads((out/(case+".json")).read_bytes())
            print("zlib replay / stored", actual.pop("zlib"), expected.pop("zlib"))
            assert actual == expected


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    if not (Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic/terminal.py").is_file()):
        raise RuntimeError("run from the repository root")
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--report-only", action="store_true", help="standard library, no operands")
    ap.add_argument("--raw", type=Path, help="verified/raw/smollm3")
    ap.add_argument("--mpfr", type=Path, help="compiled weights.so")
    ap.add_argument("--nested", type=Path, help="directory containing the authenticated nested inputs")
    a = ap.parse_args()
    if bool(a.raw) != bool(a.mpfr) or (a.nested and not a.raw) or (a.raw and a.report_only):
        ap.error("use --raw with --mpfr and optionally --nested, without --report-only")
    check()
    if not a.report_only:
        fixtures()
    if a.raw:
        native(a.raw, a.mpfr, a.nested)
    print("Paid-query checks passed.")
