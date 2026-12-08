"""Reprice unchanged decision traces for the contiguous certificate layout."""

from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
import gzip
import json

STRIDE = 784


def align(size):
    return ((size+127)//128)*128


def recost(receipt):
    old = {}
    for row in receipt["rows"]:
        arm = row["rolling"]
        bill = arm["bill"]
        assert not arm["retry"]
        group = row["group"]
        before = STRIDE*old.get(group,0)
        pages = row["sealed"]//128
        after = STRIDE*pages
        assert bill["certificate_read"]==896*pages
        bill["certificate_read"] = align(after)
        if pages != old.get(group,0):
            assert row["phase"] in ("cold","seal")
            assert bill["seal_static_write"] == 896*(pages-old.get(group,0))
            bill["seal_static_write"] = align(after)-(before//128)*128
            if before%128:
                bill["seal_certificate_boundary_read"] = 128
        old[group] = pages
        arm["bytes"] = sum(bill.values())
    return receipt


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("padded",type=Path)
    p.add_argument("out",type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    for path in sorted(args.padded.glob("*.json.gz")):
        data=path.read_bytes()
        payload=recost(json.loads(gzip.decompress(data)))
        payload["source"]["padded_receipt_sha256"]=sha256(data).hexdigest()
        payload["source"]["compact_recost_source_sha256"]=sha256(Path(__file__).read_bytes()).hexdigest()
        (args.out/path.name).write_bytes(gzip.compress(
            (json.dumps(payload,separators=(",",":"),allow_nan=False)+"\n").encode(),mtime=0))


if __name__ == "__main__":
    main()
