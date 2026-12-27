"""Verify a read-only checkpoint and reconstruct both archived MMLU input sets.

The only model inputs on disk outside this private scratch directory are the
six read-only checkpoint files under QWEN_SOURCE. No remote model code.
"""
from time import perf_counter
START = perf_counter()

import argparse
import json
import os
from pathlib import Path
import resource

from night_guard import poll
poll()
import night_data as nd
from night_data import torch
import numpy as np

PINS = Path(__file__).with_name("qwen-pins.json")
FOLDER = Path("inputs")
PANEL = FOLDER/"panels.json"
OLD_DRAW = FOLDER/"draws.json"
BANKS = FOLDER/"qwen-banks.npz"


def pins():
    assert nd.digest(PINS) == "512a37bdf064d85d1c168c526cd4968d9980d2677dee76342cc0a853ec90f9ce"
    return json.loads(PINS.read_bytes())


def source():
    root = Path(os.environ["QWEN_SOURCE"])
    poll()
    assert root.is_absolute() and root.name == "checkpoint" and root.is_dir()
    assert all((root/k).is_file() and not (root/k).is_symlink() for k in nd.DIGEST)
    return root


def check_weights():
    root = source()
    assert all(nd.digest(root/k) == v for k, v in nd.DIGEST.items())
    poll()
    return root


def rebuild():
    poll(force=True)
    t = perf_counter()
    from get_extra import ensure
    import make_panels
    ensure("mmlu")
    make_panels.PLAN = FOLDER
    obj = make_panels.build(FOLDER)
    raw = (json.dumps(obj, sort_keys=True, separators=(",", ":"))+"\n").encode()
    assert nd.hashlib.sha256(raw).hexdigest() == nd.PANEL_SHA
    if not PANEL.exists():
        with PANEL.open("xb") as f:
            f.write(raw)
    assert PANEL.read_bytes() == raw
    print("verified archived panels", len(obj["panels"]), nd.PANEL_SHA, perf_counter()-t, flush=True)


def setup():
    root = source()
    # The original offline preparer checks the six pins, full and draw digests,
    # torch precision, CPU thread count and tokenizer conventions.
    os.environ["INPUT"] = str(root.parent)
    r, panels, draws, code, meta = nd.prepare(PANEL, OLD_DRAW)
    assert r == root
    pin = pins()
    assert draws["final"] == pin["subjects"]
    rows = {}
    for j, subject in enumerate(pin["subjects"]):
        poll()
        x = nd.encode(panels["panels"][subject], code, meta["label_ids"])
        assert len(x) == 68
        assert nd.fingerprint(x[:1]+x[4:]) == pin["training"][j]
        assert nd.fingerprint(x[:4]) == pin["four"][j]
        rows[subject] = x[4:]+x[:4]
    paired = [nd.encode(r, code, meta["label_ids"]) for r in panels["calibration"]]
    assert [len(x) for x in paired] == [32, 32]
    assert len(rows) == 26
    meta.update(verify_time_since_import=perf_counter()-START, four=pin["four"],
                training=pin["training"], inputs=[nd.describe(x) for x in paired])
    poll()
    return root, rows, paired, meta


def capture():
    from capture_shared import capture as collect, raw_hash
    rebuild()
    root, rows, paired, meta = setup()
    assert not BANKS.exists()
    model = nd.load_model(root, meta)
    t = perf_counter()
    arrays = collect(model, paired[0]+paired[1])
    del model
    meta["forward_s"] = perf_counter()-t
    t = perf_counter()
    hashes = {k: raw_hash(u) for k, u in arrays.items()}
    assert len(hashes) == 96 and hashes == pins()["validation"]
    tmp = BANKS.with_suffix(".part")
    with tmp.open("wb") as f:
        np.savez(f, **arrays)
    with np.load(tmp, allow_pickle=False) as v:
        assert set(v.files) == set(hashes)
        assert all(raw_hash(v[k]) == h for k, h in hashes.items())
    tmp.rename(BANKS)
    meta.update(banks=hashes, bytes=BANKS.stat().st_size, digest=nd.digest(BANKS),
                verification_s=perf_counter()-t, all_s=perf_counter()-START,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                scripts={name: nd.digest(Path(__file__).with_name(name)) for name in
                         ("night_data.py", "make_panels.py", "capture_shared.py",
                          "get_extra.py", "recover_qwen.py", "qwen-pins.json")})
    dest = Path("receipts/qwen-capture.json")
    nd.dump(dest, meta)
    print("verified", len(hashes), len(rows), meta["all_s"], nd.digest(dest), flush=True)


if __name__ == "__main__":
    assert __debug__
    capture()
