"""Prepare a continuous text stream from the pinned PG-19 book 55871."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from tokenizers import Tokenizer


def prepare(book, tokenizer, out):
    path = Path("artifacts/kv-cache-reuse/rolling-generalization/inputs.json")
    spec = next(s for s in json.loads(path.read_bytes())["cases"] if s["id"] == "smollm3-pg19-32768")
    assert hashlib.sha256(book.read_bytes()).hexdigest() == spec["source_utf8_sha256"]
    assert hashlib.sha256(tokenizer.read_bytes()).hexdigest() == spec["tokenizer_json_sha256"]
    tok = Tokenizer.from_file(str(tokenizer))
    ids = np.asarray(tok.encode(book.read_bytes().decode(), add_special_tokens=False).ids, dtype="<u4")
    assert hashlib.sha256(ids.tobytes()).hexdigest() == spec["source_ids_sha256_le_u32"]
    assert len(ids) == spec["source_length"]
    stream = ids[:64320]
    print(hashlib.sha256(stream.tobytes()).hexdigest())
    np.save(out, stream, allow_pickle=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("book", type=Path)
    p.add_argument("tokenizer", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    prepare(args.book, args.tokenizer, args.out)
