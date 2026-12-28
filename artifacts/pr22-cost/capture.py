"""One cold, offline forward on 64 prompts. Publish digests only, never prompts or weights."""
from time import perf_counter_ns as now
START = now()

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import resource

from night_guard import poll
poll(force=True)
from cohort import HERE, LAYOUT, PAIRS, checkpoint, key
from prepare import specs, verify
from make_panels import GROUPS, rows
import night_data as nd
from night_data import torch
import numpy as np
from tokenizers import Tokenizer
import transformers
from transformers.utils import logging

torch.set_num_threads(1)
torch.set_num_interop_threads(1)
torch.set_float32_matmul_precision("highest")
logging.disable_progress_bar()
assert torch.get_num_threads() == 1 and not torch.cuda.is_available()


def digest(raw):
    assert raw.dtype == np.dtype("<u2") and raw.flags.c_contiguous
    return sha256(memoryview(raw).cast("B")).hexdigest()


def check(model):
    root = checkpoint(model)
    proof = {}
    for name, size, pin, _ in specs():
        if model == "pythia" or name.endswith(".parquet"):
            verify(Path("inputs") / name, size, pin)
            proof[name] = pin
    if model == "qwen":
        for name, pin in nd.DIGEST.items():
            item = root / name
            assert not item.is_symlink() and item.is_file() and nd.digest(item) == pin
            proof[name] = pin
            poll()
    return proof


def prompts(tag, cohort):
    tokenizer = Tokenizer.from_file(str(checkpoint(tag) / "tokenizer.json"))
    tokenizer.no_padding()
    tokenizer.no_truncation()

    def code(text):
        return tokenizer.encode(text, add_special_tokens=False).ids

    letters = [code(" " + c) for c in "ABCD"]
    assert all(len(z) == 1 for z in letters) and len({z[0] for z in letters}) == 4
    val = rows(Path("inputs"), "validation")
    counts = [len(val[s]) for group in GROUPS for s in group.split()]
    assert len(counts) == 16 and min(counts) >= 8
    offset = PAIRS.index(cohort)*4
    groups = [nd.encode([row for s in group.split() for row in val[s][offset:offset+4]],
                        code, [z[0] for z in letters]) for group in GROUPS]
    assert list(map(len, groups)) == [32, 32]
    data = groups[0]+groups[1]
    return data, dict(subject_counts=counts, groups=[nd.describe(g) for g in groups],
                      prefix=[nd.fingerprint(row[0]) for row in data])


def bf16_bits(t):
    assert t.device.type == "cpu" and torch.isfinite(t).all()
    y = t.to(torch.bfloat16).contiguous()
    assert torch.isfinite(y).all()
    return y.view(torch.uint16).numpy().copy()


def capture(model, tag, data):
    depth, prefix, layout = LAYOUT[tag]
    out = defaultdict(list)
    hooks = []
    dtypes = {}
    layers = model.get_submodule(prefix)
    assert len(layers) == depth

    def hook(i, name):
        def read(module, args):
            x = args[0]
            _, group, m, k = layout[name]
            assert x.shape == (4, 64, k) and x.dtype == torch.float32
            assert module.weight.shape == (m, k) and module.weight.dtype == torch.float32
            assert (i, name) not in seen
            seen.add((i, name))
            value = bf16_bits(x[torch.arange(4), last])
            bank = key(i, group)
            if bank in active:
                assert np.array_equal(active[bank], value)
            else:
                active[bank] = value
        return read

    try:
        for i, block in enumerate(layers):
            for name, (path, *_) in layout.items():
                op = block.get_submodule(path + "." + name)
                hooks.append(op.register_forward_pre_hook(hook(i, name)))
                dtypes[name] = str(op.weight.dtype)
        for j in range(0, 64, 4):
            poll()
            active, seen = {}, set()
            ids, last, _ = nd.tensors(data[j:j+4])
            with torch.inference_mode():
                h = model.get_submodule(prefix.split(".")[0])(input_ids=ids, use_cache=False)
                assert h.last_hidden_state.shape == (4, 64, model.config.hidden_size)
                del h
            assert len(seen) == depth*len(layout)
            for bank, value in active.items():
                out[bank].append(value)
    finally:
        for handle in hooks:
            handle.remove()
    arrays = {k: np.concatenate(v) for k, v in sorted(out.items())}
    assert all(a.shape[0] == 64 for a in arrays.values())
    return arrays, dtypes


def main(tag, cohort, attempt):
    t0 = now()
    poll()
    nd.PAD = 151643 if tag == "qwen" else 0
    checkpoint_pins = check(tag)
    t1 = now()
    data, metadata = prompts(tag, cohort)
    poll()
    t2 = now()
    cls = (transformers.AutoModelForCausalLM if tag == "qwen"
           else transformers.GPTNeoXForCausalLM)
    net, info = cls.from_pretrained(
        checkpoint(tag), local_files_only=True, use_safetensors=True, dtype=torch.float32,
        attn_implementation="eager", output_loading_info=True, trust_remote_code=False)
    assert not any(info.values())
    net.eval().requires_grad_(False)
    assert next(net.parameters()).device.type == "cpu"
    t3 = now()
    arrays, dtypes = capture(net, tag, data)
    del net
    t4 = now()
    hashes = {k: digest(z) for k, z in arrays.items()}
    if tag == "qwen" and cohort == "prior":
        assert len(hashes) == 96 and hashes == json.loads(
            (HERE/"qwen-pins.json").read_bytes())["validation"]
    # A shared capture is stored and verified once. Reject an unexpected
    # identical bank in a layer rather than silently charging it twice.
    for layer in range(LAYOUT[tag][0]):
        scoped = [h for k,h in hashes.items() if k.startswith(f"b{layer:02}_")]
        assert len(scoped) == 4 and len(set(scoped)) == len(scoped)
    stem = f"{tag}-{cohort}-{attempt}"
    path = Path(f"inputs/{stem}.npz")
    with path.open("xb") as f:
        np.savez(f, **arrays)
    with np.load(path, allow_pickle=False) as inp:
        assert {k:digest(inp[k]) for k in inp.files} == hashes
    pin = nd.digest(path)
    poll(force=True)
    t5 = now()
    elapsed = dict(process_setup=t0-START, check=t1-t0, prompt=t2-t1,
                   model=t3-t2, forward=t4-t3, write_verify=t5-t4)
    meta = dict(model=tag, cohort=cohort, attempt=attempt, checkpoint_pins=checkpoint_pins,
                scripts={f:nd.digest(HERE/f) for f in ("capture.py","cohort.py","prepare.py",
                    "night_data.py","night_guard.py","make_panels.py","transfer.json",
                    "plan.md","controls.md","qwen-pins.json","get_extra.py")},
                torch=torch.__version__, transformers=transformers.__version__, numpy=np.__version__,
                inputs=metadata, banks=hashes, file=pin, bytes=path.stat().st_size,
                unique_bytes=sum(a.nbytes for a in arrays.values()), forward_dtypes=dtypes,
                ns=elapsed, total_ns=t5-START, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    nd.dump(f"receipts/{stem}.json", meta)
    print("captured", stem, len(hashes), meta["unique_bytes"], pin, (t5-START)/1e9, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=LAYOUT)
    parser.add_argument("cohort", choices=PAIRS)
    parser.add_argument("attempt", type=int)
    args = parser.parse_args()
    main(args.model, args.cohort, args.attempt)
