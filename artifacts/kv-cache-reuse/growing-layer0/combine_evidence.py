"""Combine disjoint replay subsets with the same frozen source and inputs."""

import argparse
import gzip
import json
from pathlib import Path


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("receipts", type=Path, nargs="+")
    args = parser.parse_args()
    common = load(args.receipts[0])
    for path in args.receipts[1:]:
        addition = load(path)
        for name in ("baseline_revision", "source_sha256", "boundary_fixtures", "python", "numpy", "zlib"):
            assert common[name] == addition[name], (path, name)
        for name in ("base_file_sha256", "native_capture", "results"):
            for key, value in addition[name].items():
                existing = common[name].get(key)
                if existing is not None and value is not None:
                    assert existing == value, (path, name, key)
                if value is not None:
                    common[name][key] = value
    data = json.dumps(common, sort_keys=True, separators=(",", ":")) + "\n"
    args.output.write_bytes(gzip.compress(data.encode(), mtime=0))


if __name__ == "__main__":
    main()
