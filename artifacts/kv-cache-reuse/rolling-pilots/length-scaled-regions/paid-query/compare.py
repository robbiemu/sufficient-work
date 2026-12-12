"""Compare full regenerated files with the compressed evidence without gzip timestamp effects."""
from argparse import ArgumentParser
import gzip
import json
from pathlib import Path

from report import E, SMALL


def compare(out):
    for case in SMALL:
        for kind in ("oracle", "short", "packed", "redraw", "redraw-packed"):
            names = [f"{case}-{draw}" for draw in (1, 2)] if kind.startswith("redraw") else [case]
            for name in names:
                tail = ".json" if kind == "packed" else ".jsonl"
                actual = out/kind/(name+("" if kind == "packed" else "-0-384")+tail)
                archive = E/kind/(name+tail+".gz")
                before, after = gzip.decompress(archive.read_bytes()), actual.read_bytes()
                if kind == "packed":
                    before, after = json.loads(before), json.loads(after)
                    print("zlib stored / replay", before.pop("zlib"), after.pop("zlib"))
                if before != after:
                    raise ValueError(f"mismatched replay {actual}")
                print("verified", actual)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    compare(p.parse_args().out)
