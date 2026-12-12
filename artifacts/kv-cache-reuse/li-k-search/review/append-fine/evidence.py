"""Pin direct evidence and transitive declared inputs by repository-relative name."""
import argparse
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SEARCH = HERE.parents[1]
EXPECTED = "81fca7cc3f0b4166736914b35ee03d56e15af54bc7ee2df17b0cd644ee8ea20b"


def digest(path):
    with path.open("rb") as src:
        import hashlib
        return hashlib.file_digest(src,"sha256").hexdigest()


def build():
    names = set()
    for name in ("AGENTS.md","CONTRIBUTING.md","records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md",
                 "records/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md","records/cbe39955-05ea-4424-8308-85555b40bcfa.md",
                 "records/0699f7b2-377f-4931-a640-6dc233b3bc1a.md",
                 "artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/split-packing.md"):
        names.add(ROOT/name)
    dirs = (("append-fine",("SHA256SUMS","dependencies.sha256","policy.sha256"),False),
            ("decode-workload",("SHA256SUMS","dependencies.sha256","policy.sha256","capture.sha256","evidence.sha256","audit-inputs.sha256"),False),
            ("review/decode-workload",("SHA256SUMS","inputs.sha256"),True),
            ("review/key-codecs",("SHA256SUMS","inputs.sha256"),True),
            ("review/small-scratch",("SHA256SUMS","inputs.sha256"),True),
            ("review/aggregate-mass",("inputs.sha256",),True),
            ("review/aggregate-mass",("SHA256SUMS",),False))
    assert digest(SEARCH/"append-fine"/"SHA256SUMS") == EXPECTED
    for rel, indexes, root_relative in dirs:
        folder = SEARCH/rel
        for name in indexes:
            index = folder/name
            names.add(index)
            for entry in index.read_text().splitlines():
                value, fname = entry.split(maxsplit=1)
                file = ((ROOT if root_relative else folder)/fname).resolve()
                assert digest(file)==value, file
                names.add(file)
    return "".join(f"{digest(x)}  {x.relative_to(ROOT)}\n" for x in sorted(names))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.output.write_text(build())
