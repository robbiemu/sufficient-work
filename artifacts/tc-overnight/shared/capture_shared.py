"""Collect one answer-cue input per dense map from the common FP32 baseline."""
from collections import defaultdict
import hashlib
import os
from pathlib import Path
import resource
from time import perf_counter

import numpy as np
import torch

from night_data import (SCRIPTS, LIMIT, digest, dump, prepare, tensors, encode, describe,
                        load_model)
from night_guard import poll

PROJECTION = {
    "q_proj": ("self_attn", "qkv", 896, 896),
    "k_proj": ("self_attn", "qkv", 128, 896),
    "v_proj": ("self_attn", "qkv", 128, 896),
    "o_proj": ("self_attn", "o", 896, 896),
    "gate_proj": ("mlp", "gate_up", 4864, 896),
    "up_proj": ("mlp", "gate_up", 4864, 896),
    "down_proj": ("mlp", "down", 896, 4864),
}


def bank_id(i, group):
    return f"b{i:02d}_{group}"


def raw_hash(a):
    assert a.dtype == np.dtype("<u2") and a.flags.c_contiguous
    return hashlib.sha256(memoryview(a).cast("B")).hexdigest()


def bits(x):
    assert x.device.type == "cpu" and torch.isfinite(x).all()
    return x.to(torch.bfloat16).contiguous().view(torch.uint16).numpy().copy()


def as_float(raw):
    """Recover exact BF16 values by inserting 16 low zero bits."""
    if raw.dtype != np.dtype("<u2"):
        raise ValueError("need little endian uint16")
    x = np.left_shift(raw.astype(np.uint32),16).view(np.float32)
    if not np.isfinite(x).all():
        raise ValueError("nonfinite BF16")
    return x


def capture(model, rows):
    assert len(rows) == 64
    pieces = defaultdict(list)
    handles = []
    seen = {}
    def hook(i, name):
        def receive(mod, args):
            assert (i,name) not in seen
            seen[i,name] = True
            a = args[0]
            _,group,m,d = PROJECTION[name]
            assert a.shape == (4,LIMIT,d) and a.dtype == torch.float32
            assert mod.weight.shape == (m,d)
            col = bits(a[torch.arange(4),last])
            key = bank_id(i,group)
            if key in current:
                # These shared activations have equal stored BF16 inputs.
                assert np.array_equal(current[key],col)
            else:
                current[key] = col
        return receive
    try:
        for i,block in enumerate(model.model.layers):
            for name,(path,*_) in PROJECTION.items():
                op = getattr(getattr(block,path),name)
                handles.append(op.register_forward_pre_hook(hook(i,name)))
        assert len(handles) == 168
        for p in range(0,len(rows),4):
            poll()
            current,seen = {},{}
            ids,last,_ = tensors(rows[p:p+4])
            with torch.inference_mode():
                out = model.model(input_ids=ids,use_cache=False).last_hidden_state
                assert out.shape == (4,LIMIT,896)
            assert len(current) == 96 and len(seen) == 168
            for k,v in current.items():
                pieces[k].append(v)
    finally:
        for h in handles:
            h.remove()
    arrays = {k:np.concatenate(v) for k,v in sorted(pieces.items())}
    for x in arrays.values():
        assert x.shape[0] == 64 and np.array_equal(bits(torch.from_numpy(as_float(x))),x)
    return arrays


def main():
    start = perf_counter()
    source = Path("data/activations.npz")
    receipt = Path("receipt/capture.json")
    if source.exists() or receipt.exists():
        raise FileExistsError("capture already present")
    root, data, draws, code, meta = prepare("data/panels.json", SCRIPTS/"draws.json")
    model = load_model(root,meta)
    setup = perf_counter()
    groups = [encode(v,code,meta["label_ids"]) for v in data["calibration"]]
    assert [len(x) for x in groups] == [32,32]
    meta.update(inputs=[describe(v) for v in groups])
    ready = perf_counter()
    arrays = capture(model,groups[0]+groups[1])
    after = perf_counter()
    poll()
    tmp = source.with_suffix(".new")
    with tmp.open("wb") as f:
        np.savez(f,**arrays)
    ids = {k:raw_hash(v) for k,v in arrays.items()}
    with np.load(tmp,allow_pickle=False) as check:
        assert sorted(check.files) == sorted(ids)
        assert all(raw_hash(check[k]) == v for k,v in ids.items())
    pin = digest(tmp)
    os.link(tmp,source)
    tmp.unlink()
    meta.update(activation_sha256=pin, activation_bytes=source.stat().st_size, banks=ids,
                capture_sha256=digest(__file__), numpy=np.__version__, layout=PROJECTION,
                batch=4, setup_s=setup-start, encode_s=ready-setup, forward_s=after-ready,
                store_and_verify_s=perf_counter()-after, total_s=perf_counter()-start,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    dump(receipt,meta)
    print("captured",len(ids),round(meta["total_s"],3),digest(receipt),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
