"""Make only the completed pair of score passes resumable across load stops.

The scoring, population direction, metric logic and panel order come from the
pinned driver. The transient, private checkpoint is never an evaluation input
to another task. Reopen and hash-check it even on an uninterrupted invocation.
"""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import tempfile
from time import perf_counter

import numpy as np
import torch

import night_panel as engine
from night_data import digest, dump, fingerprint
from night_guard import poll
from night_direction import Tape
from night_score import Embedding, Head

HERE = Path.cwd().resolve()
FOLDER = HERE / "partial"
DRIVER = digest(__file__)
LIVE = {}


class FileTape(Tape):
    def __init__(self, paths, mode):
        super().__init__(0)
        self.streams = [p.open(mode) for p in paths]
        self.digests = [[] for _ in paths]


def snapshot(enc, first):
    return fingerprint(dict(rows=enc, first=first, source=engine.source(), resume=DRIVER))


def create(model, enc, first, key, marker):
    """Leave only a complete manifest addressable, even after a hard exit."""
    folder = Path(tempfile.mkdtemp(dir=FOLDER, prefix="pass-"))
    assert folder.parent == FOLDER
    paths = [folder/f"block-{i:02d}" for i in range(24)]
    start = perf_counter()
    result = {}
    with FileTape(paths, "xb+") as tape:
        for mode in (first, "head" if first == "full" else "full"):
            full = mode == "full"
            saved, _, check = engine.pass_scores(model, enc, full, tape if full else None)
            result[mode] = saved
            if full:
                folded = check
        if folded != [r[2] for r in result["head"]["rows"]]:
            raise ArithmeticError("folded head differs")
        charged = perf_counter()-start
        for stream in tape.streams:
            stream.flush()
        for i,(e,small) in enumerate(zip(tape.emb,tape.small,strict=True)):
            np.savez(folder/f"emb-{i:02d}.npz", ids=e.ids.numpy(), dx=e.dx.numpy(),
                     h=e.readout.h.numpy(), residual=e.readout.residual.numpy(), small=small.numpy())
        pairs = [[[a.hex(), b.hex()] for a,b in group] for group in tape.digests]
        index = dict(key=key, scores=result, sizes=tape.sizes, widths=tape.widths,
                     write_s=tape.write_s, score_pair_s=charged, pairs=pairs, files={})
    for path in sorted(folder.iterdir()):
        poll()
        index["files"][path.name] = digest(path)
    index["save_s"] = perf_counter()-start-charged
    dump(folder/"index.json", index)
    pointer = dict(folder=folder.name, sha256=digest(folder/"index.json"))
    dump(folder/"marker", pointer)
    # Same filesystem, no replacement of an existing pointer.
    os.link(folder/"marker", marker)
    print("checkpoint", key[:12], pointer["sha256"], flush=True)


def restore_and_finish(model, key, marker, resumed):
    poll()
    start = perf_counter()
    pointer = json.loads(marker.read_bytes())
    folder = (FOLDER/pointer["folder"]).resolve(strict=True)
    assert folder.parent == FOLDER and folder.name.startswith("pass-")
    meta = folder/"index.json"
    assert digest(meta) == pointer["sha256"]
    index = json.loads(meta.read_bytes())
    assert index["key"] == key and index["sizes"] == [4]*16
    paths = [folder/f"block-{i:02d}" for i in range(24)]
    emb = [folder/f"emb-{j:02d}.npz" for j in range(16)]
    assert set(index["files"]) == {p.name for p in paths+emb}
    for p in paths+emb:
        poll()
        assert p.resolve(strict=True) == p and digest(p) == index["files"][p.name]
    trial = index["scores"]
    with FileTape(paths, "rb") as tape:
        tape.digests = [[(bytes.fromhex(a), bytes.fromhex(b)) for a,b in layer]
                        for layer in index["pairs"]]
        tape.widths = tuple(index["widths"])
        tape.sizes, tape.write_s = index["sizes"], index["write_s"]
        for p in emb:
            with np.load(p, allow_pickle=False) as raw:
                ids, dx, h, residual, small = (torch.from_numpy(raw[k]) for k in
                                               ("ids","dx","h","residual","small"))
            tape.emb.append(Embedding(ids, dx, Head(h, residual)))
            tape.small.append(small)
        for f in tape.streams:
            f.seek(0, os.SEEK_END)
        setup = perf_counter()-start
        trial["direction"] = tape.finish(model, trial["head"]["order"][:16], trial["full"]["order"][:16])
    trial["checkpoint"] = dict(resumed=resumed, source=DRIVER, key=key,
                               score_pair_s=index["score_pair_s"], save_s=index["save_s"],
                               restore_s=setup, index_sha256=pointer["sha256"])
    LIVE[key] = folder, marker
    return trial, *([r[2] for r in trial[mode]["rows"]] for mode in ("head","full"))


def measure(model, enc, first):
    key = snapshot(enc, first)
    marker = FOLDER/key
    resumed = marker.exists()
    if not resumed:
        create(model, enc, first, key, marker)
    return restore_and_finish(model, key, marker, resumed)


def complete(path, record):
    dump(path, record)
    if "checkpoint" in record:
        key = record["checkpoint"]["key"]
        folder, marker = LIVE.pop(key)
        assert folder.parent == FOLDER and folder.name.startswith("pass-")
        assert folder.resolve() == folder and marker == FOLDER/key
        # Only this result's private staging files, after writing the result.
        marker.unlink()
        shutil.rmtree(folder)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    FOLDER.mkdir(mode=0o700, exist_ok=True)
    if FOLDER.resolve() != FOLDER or FOLDER.stat().st_mode & 0o077:
        raise PermissionError("need a private directory")
    engine.measure = measure
    engine.dump = complete
    engine.main()
