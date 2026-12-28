"""Capture new gradient evidence and perform direct-autograd subset comparisons."""
from time import perf_counter
START = perf_counter()

import argparse
from hashlib import sha256
import gzip
import json
import os
from pathlib import Path
import resource
import sys

from night_guard import poll
import features as ft
import numpy as np

FOLDER = Path("receipts/selection")
CORPORA = ("easy", "challenge", "openbook", "hellaswag")
LOSSES = ("letter", "text")


def tasks(phase):
    if phase in ("smoke", "development"):
        return [("dev0", loss, None) for loss in LOSSES]
    if phase == "backward":
        return [(kind+"0", loss, stop) for stop in ("attn", "mlp")
                for kind in CORPORA for loss in LOSSES]
    assert phase == "primary"
    return [(kind+str(j), loss, None) for j in range(8) for kind in CORPORA for loss in LOSSES]


def log(**kw):
    print(json.dumps(kw, sort_keys=True, allow_nan=False), flush=True)


def pack(mat):
    m = mat.shape[-1]
    return mat[:, *np.triu_indices(m)].tolist()


def err(ref, direct):
    out = {}
    for name, a, b in (("full", ref.sum(0), direct.sum(0)), ("head", ref[0], direct[0])):
        diag = a.diagonal()
        assert np.all(diag > 0.0)
        z = np.abs(a-b)/np.sqrt(diag[:, None]*diag[None, :])
        out[name] = {"all": float(z.max()), "diag": float(z.diagonal().max())}
    return out


def acquire(model, key, loss, stop, phase):
    t0 = perf_counter()
    poll(force=True)
    rows = ft.panel(key)
    indices = ft.AUDIT if phase == "smoke" else tuple(range(68))
    t1 = perf_counter()
    feats, losses = ft.factors(model, rows, loss, indices, stop=stop)
    t2 = perf_counter()
    matrices = ft.full_grams(model, feats)
    del feats
    t3 = perf_counter()
    audit = None
    if stop is None and key.endswith("0"):
        direct, values = ft.explicit_grams(model, rows, loss)
        loc = [indices.index(i) for i in ft.AUDIT]
        reference = matrices[:, loc, :][:, :, loc]
        errors = err(reference, direct)
        audit = dict(ids=ft.AUDIT, direct=pack(direct), errors=errors, losses=values)
    elif stop:
        ref = FOLDER / f"{key}-{loss}.json.gz"
        assert json.loads(gzip.decompress(ref.read_bytes()))["losses"] == losses.tolist()
    t4 = perf_counter()
    out = dict(key=key, loss=loss, stop=stop, groups=ft.GROUPS, ids=indices,
               losses=losses.tolist(), grams=pack(matrices), audit=audit,
               seconds=dict(guard_read=t1-t0, factors=t2-t1, gram=t3-t2, check=t4-t3),
               peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    assert np.isfinite(matrices).all()
    return out


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("phase", choices=["smoke", "development", "primary", "backward"])
    ap.add_argument("begin", type=int, nargs="?", default=0)
    ap.add_argument("end", type=int, nargs="?", default=100)
    a = ap.parse_args()
    poll(force=True)
    FOLDER.mkdir(exist_ok=True)
    digests = {name: sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
               for name in ("collect.py", "features.py", "prepare.py")}
    t0 = perf_counter()
    model = ft.checkpoint()
    import transformers
    log(phase=a.phase, versions=[sys.version.split()[0], np.__version__, ft.torch.__version__,
                                transformers.__version__], code=digests, import_s=t0-START,
        checkpoint_s=perf_counter()-t0, parameters=sum(p.numel() for p in model.parameters()))
    for j, (key, loss, stop) in enumerate(tasks(a.phase)):
        if not (a.begin <= j < a.end):
            continue
        name = key+"-"+loss+(("-"+stop) if stop else "")+("-smoke" if a.phase == "smoke" else "")
        dest = FOLDER / (name+".json.gz")
        if dest.exists():
            resume = json.loads(gzip.decompress(dest.read_bytes()))
            assert resume["code"] == digests and resume["key"] == key and resume["loss"] == loss
            assert resume["stop"] == stop and len(resume["grams"]) == len(ft.GROUPS)
            log(j=j, name=name, resume=True)
            continue
        started = perf_counter()
        rec = acquire(model, key, loss, stop, a.phase)
        rec["code"] = digests
        if rec["audit"] is not None:
            log(j=j, name=name, errors=rec["audit"]["errors"])
        packed = json.dumps(rec, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
        data = gzip.compress(packed+b"\n", compresslevel=5, mtime=0)
        tmp = dest.with_suffix(".part."+str(os.getpid()))
        with tmp.open("xb") as f:
            f.write(data)
        tmp.rename(dest)
        log(j=j, name=name, sha256=sha256(data).hexdigest(), seconds=rec["seconds"],
            peak_kib=rec["peak_kib"], total_s=perf_counter()-started)
        poll()


if __name__ == "__main__":
    run()
