"""Read the already authenticated local model and forward capture, without loading a model."""
from hashlib import sha256
import json
import os
from math import prod
from pathlib import Path
import sys
from time import perf_counter_ns as now
import numpy as np
import cohort

BIG = {
    "q_proj": ("self_attn", "qkv", 3584, 3584),
    "k_proj": ("self_attn", "qkv", 512, 3584),
    "v_proj": ("self_attn", "qkv", 512, 3584),
    "o_proj": ("self_attn", "o", 3584, 3584),
    "gate_proj": ("mlp", "gate_up", 18944, 3584),
    "up_proj": ("mlp", "gate_up", 18944, 3584),
    "down_proj": ("mlp", "down", 3584, 18944),
}
MODELS = {**cohort.LAYOUT, "qwen7": (28, "model.layers", BIG)}
DTYPES = {"BF16": "<u2", "F16": "<f2", "F32": "<f4"}


def info(model, number):
    n, _, layout = MODELS[model]
    assert number in range(n)
    index = [0, n//2] + [j for j in range(n) if j not in (0, n//2)]
    return index.index(number) * len(layout), number in index[:2]


def digest(a):
    return sha256(memoryview(a).cast("B")).hexdigest()


def widen(x):
    assert x.dtype == np.dtype("<u2")
    return np.left_shift(x, 16, dtype=np.uint32).view(np.float32)


def bf16(data, kind):
    if kind == "BF16":
        out = widen(data)
    else:
        floats = data.astype(np.float32)
        assert np.isfinite(floats).all()
        bits = floats.view(np.uint32)
        half_even = (bits + 32767 + ((bits >> 16) & 1)) >> 16
        out = widen(half_even.astype(np.uint16))
    assert np.isfinite(out).all()
    return out


class Census:
    """Source bytes were SHA-checked at acquisition. Verify handoff and record reads."""

    def __init__(self, model, split, poll):
        self.model, self.split = model, split
        self.depth, self.prefix, self.layout = MODELS[model]
        assert sys.byteorder == "little" and split in cohort.PAIRS
        root = Path("inputs/qwen7") if model == "qwen7" else cohort.checkpoint(model)
        attempt = 8 if model == "qwen7" else 1
        name = f"{model}-{split}-{attempt}"
        capture = Path(f"receipts/{name}.json").read_bytes()
        self.record = sha256(capture).hexdigest()
        if model == "qwen7":
            admission = json.loads(Path("receipts/admission.json").read_bytes())
            assert admission["captures"][split] == self.record and admission["verified"] == 224
        self.meta = json.loads(capture)
        assert self.meta["model"] == model and self.meta["cohort"] == split
        assert self.meta["attempt"] == attempt and len(self.meta["banks"]) == 4*self.depth
        path = Path(f"inputs/{name}.npz")
        assert path.stat().st_size == self.meta["bytes"]
        self.banks = np.load(path, allow_pickle=False)
        assert sorted(self.banks.files) == sorted(self.meta["banks"])
        self.spans = {}
        pinned = self.meta["checkpoint_pins"]
        if model == "qwen7":
            names = [k for k in json.loads((cohort.HERE/"qwen7.json").read_bytes())["files"]
                     if k.endswith(".safetensors")]
        else:
            names = ["model.safetensors"]
        self.files = {}
        for name in names:
            poll()
            key = "pythia/"+name if model == "pythia" else name
            file = root/name
            assert not file.is_symlink() and key in pinned
            with file.open("rb") as f:
                count = int.from_bytes(f.read(8), "little")
                assert 0 < count < 1 << 22
                raw = f.read(count)
                header = json.loads(raw)
            self.files[name] = dict(pin=pinned[key], size=file.stat().st_size, header=sha256(raw).hexdigest())
            for field, item in header.items():
                if field == "__metadata__":
                    continue
                start, end = item["data_offsets"]
                assert 0 <= start <= end <= self.files[name]["size"]-count-8 and field not in self.spans
                self.spans[field] = (file, 8+count+start, end-start, item["shape"], item["dtype"])

    def inputs(self, i):
        xs = {}
        t0 = now()
        for path, group, m, k in self.layout.values():
            if group not in xs:
                name = cohort.key(i, group)
                z = self.banks[name]
                assert z.shape == (64, k) and digest(z) == self.meta["banks"][name]
                xs[group] = widen(z)
            assert xs[group].shape == (64, k)
        assert len(xs) == 4
        return xs, now()-t0

    def weight(self, i, name):
        t0 = now()
        block, _, m, k = self.layout[name]
        file, start, size, shape, kind = self.spans[f"{self.prefix}.{i}.{block}.{name}.weight"]
        assert shape == [m, k] and size == prod(shape)*np.dtype(DTYPES[kind]).itemsize
        with file.open("rb") as f:
            f.seek(start)
            raw = np.fromfile(f, DTYPES[kind], count=m*k).reshape(m, k)
            if self.model == "qwen7":
                stat = os.fstat(f.fileno())
                assert stat.st_uid == os.getuid() and stat.st_nlink == 1
                os.posix_fadvise(f.fileno(), start, size, os.POSIX_FADV_DONTNEED)
        weight = bf16(raw, kind)
        receipt = dict(dtype=kind, bytes=size, source=digest(raw), converted=digest(weight))
        del raw
        receipt["ns"] = now()-t0
        return weight, receipt
