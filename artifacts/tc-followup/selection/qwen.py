"""All candidate Gram entries missing from the Qwen selection archive.

This reuses the exact original FP32 activation and cotangent path. Parameter
rows are formed in FP64. Scratch is anonymous, one subject at a time.
"""
from time import perf_counter
START = perf_counter()

import argparse
from contextlib import ExitStack
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
import os
import gc
import ctypes
import shutil
from tempfile import TemporaryFile

from night_guard import poll
from recover_qwen import setup, nd, torch
import night_score as ns
import numpy as np

DEST = Path("receipts/qwen")
BATCH = 4
DIM = 68
PIECES = ("readout", "input", "cross", "small")+tuple(
    f"{part}{j}" for j in range(24) for part in ("attention", "mlp"))


def log(**x):
    print(json.dumps(x, sort_keys=True, allow_nan=False), flush=True)


def encode(x):
    return (json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()


def trim():
    gc.collect()
    ctypes.CDLL(None).malloc_trim(0)
    text = Path("/proc/self/status").read_text()
    info = {s.split(":")[0]: int(s.split()[1]) for s in text.splitlines() if s.startswith(("VmRSS:", "VmSize:", "VmPeak:"))}
    log(memory_kib=info)


def gram(x):
    m = x.flatten(1).double()
    return m @ m.T


def embedding(ids, dx, h, logits):
    n, tokens, d = dx.shape
    assert (n, tokens, d) == (68, 64, 896)
    _, inv = torch.unique(ids, return_inverse=True)
    f = torch.bincount(inv.flatten()).tolist()
    index = inv.flatten().argsort()
    val = dx.flatten(0, 1).double()[index]
    owners = index//tokens
    repeated = torch.zeros((n, n), dtype=torch.double)
    start = 0
    for count in f:
        entry = val[start:start+count]
        idx = owners[start:start+count]
        if count == 1:
            repeated[idx[0], idx[0]] += entry[0].dot(entry[0])
        else:
            rows = val.new_zeros((n, d)).index_add_(0, idx, entry)
            repeated += gram(rows)
        start += count
    assert start == n*tokens
    # [owner of token, position, owner of readout].
    weights = logits.T[ids].double()
    cross = ((dx.double() @ h.double().T)*weights).sum(1)
    return gram(h)*sum(gram(d) for d in logits.split(8192, dim=1)), repeated, cross+cross.T


def outer(x, d):
    assert len(x) == len(d) == DIM and x.shape[1] == d.shape[1] == 64
    n, _, p = x.shape
    q = d.shape[2]
    # Form the smaller feature once in double and split the other in slabs.
    if p > q:
        x, d = d, x
        p, q = q, p
    assert p <= 896 and q <= 9728
    base = x.double()
    result = torch.zeros((n, n), dtype=torch.double)
    for piece in d.split(64, dim=-1):
        poll()
        block = torch.bmm(piece.double().transpose(1, 2), base)
        assert block.shape[2] == p
        result += gram(block)
        del block
    return result


class Spool:
    def __init__(self, stack):
        self.stack = stack
        self.files = {}
        self.layout = {}
        self.total = 0
        self.pages = []

    def store(self, key, tensor):
        assert tensor.shape[0] == BATCH
        data = tensor.detach().contiguous().numpy()
        if key not in self.files:
            self.files[key] = []
            self.layout[key] = data.shape[1:], data.dtype
        assert self.layout[key] == (data.shape[1:], data.dtype)
        f = self.pages[-1]
        self.files[key].append((f, f.tell(), data.nbytes))
        assert f.write(memoryview(data).cast("B")) == data.nbytes
        self.total += data.nbytes

    def load(self, key):
        group = self.files.pop(key)
        shape, dtype = self.layout[key]
        data = np.empty((DIM, *shape), dtype=dtype)
        assert BATCH*len(group) == DIM
        for i, (f, pos, length) in enumerate(group):
            buf = memoryview(data[i*BATCH:(i+1)*BATCH]).cast("B")
            assert buf.nbytes == length
            f.seek(pos)
            assert f.readinto(buf) == length
            # Retire only our own completed numerical scratch.
            os.posix_fadvise(f.fileno(), pos, length, os.POSIX_FADV_DONTNEED)
        return torch.from_numpy(data)

    def stash(self, block):
        f = self.stack.enter_context(TemporaryFile(buffering=0))
        self.pages.append(f)
        self.store("ids", block.emb.ids)
        self.store("dx", block.emb.dx)
        self.store("h", block.emb.readout.h)
        self.store("logits", block.emb.readout.residual)
        self.store("small", block.small)
        assert len(block.blocks) == 24
        for j, layer in enumerate(block.blocks):
            for k, tensor in vars(layer).items():
                self.store((j, k), tensor)
        # Limit dirty page accumulation to one physical batch.
        f.flush()
        os.fdatasync(f.fileno())
        os.posix_fadvise(f.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)


def acquire(model, rows, spool):
    times, partial, pair_check = [], [], []
    # Compare the first and last candidate groups and all four validation rows.
    for j in range(0, DIM, BATCH):
        poll(force=True)
        assert shutil.disk_usage(".").free > 16*(1 << 30)
        t = perf_counter()
        block, cost = ns.evaluate(model, rows[j:j+BATCH], True)
        checkpoint = perf_counter()
        if j in (0, 60, 64):
            other = block.one(0)
            # Original streaming contraction on positions (0:4,0), (60:64,60), (64:68,64).
            pair_check.append(dict(index=j, values=block.parts(other).tolist()))
            del other
        check = perf_counter()
        spool.stash(block)
        del block
        partial.append(cost)
        times.append(dict(model=checkpoint-t, check=check-checkpoint, write=perf_counter()-check))
    return dict(times=times, partial=partial, control=pair_check,
                bytes=spool.total)


def contract(spool, audit):
    t = perf_counter()
    entries = list(embedding(*(spool.load(k) for k in ("ids", "dx", "h", "logits"))))
    entries.append(gram(spool.load("small")))
    front = perf_counter()-t
    layers = []
    for j in range(24):
        poll()
        t = perf_counter()

        def pair(k, l):
            return outer(spool.load((j, k)), spool.load((j, l)))
        attention = pair("q", "dq")+pair("o", "do")
        mid = perf_counter()
        feed = pair("u", "du")+pair("v", "dv")
        entries.extend((attention, feed))
        layers.append([mid-t, perf_counter()-mid])
    assert not spool.files
    g = torch.stack(entries)
    assert g.shape == (len(PIECES), DIM, DIM) and torch.isfinite(g).all()
    g = ((g+g.mT)*.5).numpy()
    ref = g.sum(axis=0)
    assert np.all(ref.diagonal() > 0) and np.all(g[0].diagonal() > 0)
    err, comp_err = [], []
    by_part = np.concatenate([g[:4], g[4:].reshape(24, 2, DIM, DIM).sum(1)], axis=0)
    for block in audit["control"]:
        j = block["index"]
        for k, pieces in enumerate(block["values"]):
            norm = np.sqrt(ref[j, j]*ref[j+k, j+k])
            err.append(abs(ref[j+k, j]-sum(pieces))/norm)
            old = [*pieces[:2], sum(pieces[2:4]), *pieces[4:]]
            comp_err.append(np.abs(by_part[:, j+k, j]-old).max()/norm)
    audit.update(front=front, layers=layers, max_error=float(max(err)),
                 max_piece_error=float(max(comp_err)))
    assert max(err+comp_err) < 1e-9
    return g


def run():
    poll(force=True)
    ap = argparse.ArgumentParser()
    ap.add_argument("begin", type=int)
    ap.add_argument("end", type=int)
    a = ap.parse_args()
    assert 0 <= a.begin < a.end <= 26
    code = {name: nd.digest(Path(__file__).with_name(name)) for name in
            ("night_data.py", "night_score.py", "recover_qwen.py", "qwen-pins.json",
             "qwen.py", "night_guard.py", "one_cpu.sh")}
    DEST.mkdir(exist_ok=True)
    root, cases, _, meta = setup()
    log(startup=perf_counter()-START, scripts=code, version=meta["torch"])
    for j, (task, rows) in enumerate(cases.items()):
        if not a.begin <= j < a.end:
            continue
        poll(force=True)
        file = DEST/f"final-{j:02d}.json.gz"
        if file.exists():
            old = json.loads(gzip.decompress(file.read_bytes()))
            assert old["code"] == code and old["idx"] == j and old["subject"] == task
            assert old["ids"] == meta["training"][j] and old["validation"] == meta["four"][j]
            continue
        t0 = perf_counter()
        trim()
        model = nd.load_model(root, meta)
        t1 = perf_counter()
        with ExitStack() as context:
            spool = Spool(context)
            audit = acquire(model, rows, spool)
            del model
            trim()
            t2 = perf_counter()
            log(idx=j, load=t1-t0, forward_reverse_write=t2-t1, bytes=audit["bytes"])
            g = contract(spool, audit)
        t3 = perf_counter()
        audit.update(load=t1-t0, acquire=t2-t1, contract=t3-t2)
        rec = dict(idx=j, subject=task, code=code, audit=audit, ids=meta["training"][j],
                   validation=meta["four"][j], groups=PIECES,
                   grams=g[:, *np.triu_indices(DIM)].tolist(),
                   peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        data = gzip.compress(encode(rec), compresslevel=5, mtime=0)
        tmp = file.with_suffix(".part")
        with tmp.open("wb") as f:
            f.write(data)
        tmp.rename(file)
        log(idx=j, sha256=sha256(data).hexdigest(), seconds=perf_counter()-t0, peak=rec["peak"],
            gram=t3-t2, direct=audit["max_error"], pieces=audit["max_piece_error"])


if __name__ == "__main__":
    assert __debug__
    run()
