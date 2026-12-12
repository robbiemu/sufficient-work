"""Causal original ingress files and output-side address receipts."""
from pathlib import Path
import os
import traceback

from operators import archive4
from schedule import ROW


def sources(root, reader_dirs):
    for name in ("K", "V"):
        original = root / name
        original.touch()
        for folder, prefix in reader_dirs:
            folder.mkdir(parents=True, exist_ok=True)
            os.link(original, folder / (prefix + name))


def ingress(root, native, start, stop):
    for name, field in (("K", "key_words"), ("V", "value_words")):
        with (root / name).open("ab", buffering=0) as dest:
            assert dest.tell() == start*ROW
            assert dest.write(native[field][start:stop].tobytes()) == (stop-start)*ROW
            assert dest.tell() == stop*ROW


def original(root, name, j):
    with (root / name).open("rb", buffering=0) as src:
        return archive4.read_at(src, j*128*ROW, 128*ROW)


def failure(exc):
    return {"status": "failure", "exception": type(exc).__name__, "detail": str(exc),
            "traceback": traceback.format_exception(exc)}
