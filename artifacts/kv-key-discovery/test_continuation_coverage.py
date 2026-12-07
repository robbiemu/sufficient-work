"""Exercise the continuation CLI's input coverage checks without loading BF16 operands."""
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


PACKET = Path(__file__).resolve().parent
MANIFEST = PACKET.parent / "rekv-engineering/panel/pins/manifest.json"


def expect_rejection(root, manifest, diagnostic, *extra):
    manifest_path = root / "manifest.json"
    manifest_path.write_text(json.dumps(manifest))
    result = subprocess.run(
        [sys.executable, "-B", str(PACKET / "verify_continuation.py"),
         "--manifest", str(manifest_path), "--captures", str(root), *extra],
        capture_output=True, text=True,
    )
    assert result.returncode != 0 and diagnostic in result.stderr and not result.stdout, result


def main():
    panel = json.loads(MANIFEST.read_text())
    with TemporaryDirectory() as directory:
        root = Path(directory)
        expect_rejection(root, {"prompts": []}, "Manifest covers 0 calls")
        partial = dict(panel, prompts=panel["prompts"][:-1])
        expect_rejection(root, partial, "Manifest covers 224 calls")
        duplicate = dict(panel, primary_offsets=panel["primary_offsets"] + panel["primary_offsets"][:1])
        expect_rejection(root, duplicate, "Manifest repeats call identity")

        with gzip.open(PACKET / "paired.json.gz", "rt") as stream:
            receipt = json.load(stream)
        receipt_path = root / "masks.json"
        rows = receipt["rows"]
        receipt_path.write_text(json.dumps(dict(receipt, rows=rows + rows[:1])))
        expect_rejection(root, panel, "Duplicate call identities in receipt", "--masks", str(receipt_path))
        receipt_path.write_text(json.dumps(dict(receipt, rows=[dict(rows[0], position=-1), *rows[1:]])))
        expect_rejection(root, panel, "1 missing and 1 unexpected calls", "--masks", str(receipt_path))
    print("Continuation verifier rejects empty, partial, duplicate and mismatched coverage.")


if __name__ == "__main__":
    main()
