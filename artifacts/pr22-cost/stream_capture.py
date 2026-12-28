"""Offline, layer-at-a-time Qwen2.5 capture. Run under one_cpu16.sh in private staging."""
from time import perf_counter_ns as now
START = now()

import argparse
import gc
from collections import Counter, namedtuple
from contextlib import contextmanager
from hashlib import sha256
import json
from math import prod
import os
from pathlib import Path
import resource
import sys
from tempfile import NamedTemporaryFile

import cohort
from cohort import HERE, PAIRS, key

LAYOUT = {
    "qwen": cohort.LAYOUT["qwen"],
    "qwen7": (28, "model.layers", {
        "q_proj": ("self_attn", "qkv", 3584, 3584),
        "k_proj": ("self_attn", "qkv", 512, 3584),
        "v_proj": ("self_attn", "qkv", 512, 3584),
        "o_proj": ("self_attn", "o", 3584, 3584),
        "gate_proj": ("mlp", "gate_up", 18944, 3584),
        "up_proj": ("mlp", "gate_up", 18944, 3584),
        "down_proj": ("mlp", "down", 3584, 18944),
    }),
}
SCRIPTS = ("stream_capture.py", "capture.py", "cohort.py", "prepare.py", "night_data.py",
           "night_guard.py", "make_panels.py", "transfer.json", "plan.md", "controls.md",
           "larger.md", "memory.md", "one_cpu16.sh", "qwen7.json", "qwen-pins.json", "get_extra.py")
Span = namedtuple("Span", "path offset shape")


def tensor_index(root, pins):
    """Only for verified BF16 shards. Offset is absolute, in bytes."""
    entries = {}
    total = 0
    shards = sorted(n for n in pins if n.endswith(".safetensors"))
    assert shards and sys.byteorder == "little"
    for name in shards:
        path = root / name
        assert Path(name).name == name and not path.is_symlink()
        with path.open("rb") as f:
            size = int.from_bytes(f.read(8), "little")
            assert 0 < size <= 1 << 20
            header = json.loads(f.read(size))
        header.pop("__metadata__", None)
        cursor = 0
        for k, v in sorted(header.items(), key=lambda item: item[1]["data_offsets"][0]):
            start, end = v["data_offsets"]
            shape = tuple(v["shape"])
            assert k not in entries and v["dtype"] == "BF16" and min(shape) > 0
            assert start == cursor and end - start == 2 * prod(shape)
            entries[k] = Span(path, 8 + size + start, shape)
            cursor = end
        assert 8 + size + cursor == path.stat().st_size
        total += cursor
    if len(shards) > 1:
        name = "model.safetensors.index.json"
        assert name in pins
        index = json.loads((root / name).read_bytes())
        assert {k: v.path.name for k, v in entries.items()} == index["weight_map"]
        assert total == index["metadata"]["total_size"]
    return entries


def checked_inputs(tag):
    import capture as cap
    if tag == "qwen":
        return cohort.checkpoint(tag), cap.check(tag), cap.nd.REVISION
    root = Path("inputs/qwen7")
    manifest = json.loads((HERE/"qwen7.json").read_bytes())
    assert not root.is_symlink()
    pins = {}
    for name, (size, pin) in manifest["files"].items():
        assert Path(name).name == name
        cap.verify(root/name, size, pin)
        # Drop only this run's private 7B shard pages after the digest pass.
        # Loading a layer will read its own byte range again.
        if name.endswith(".safetensors"):
            with (root/name).open("rb") as private:
                stat = os.fstat(private.fileno())
                assert stat.st_uid == os.getuid() and stat.st_nlink == 1
                os.posix_fadvise(private.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
        pins[name] = pin
    for name, size, pin, _ in cap.specs():
        if name.endswith(".parquet"):
            cap.verify(Path("inputs")/name, size, pin)
            pins[name] = pin
    # Reuse capture.prompts with its original tokenizer only after checking both.
    size, pin = manifest["files"]["tokenizer.json"]
    assert cap.nd.DIGEST["tokenizer.json"] == pin
    cap.verify(cohort.checkpoint("qwen")/"tokenizer.json", size, pin)
    return root, pins, manifest["revision"]


def embedding(span, ids, config):
    """Gather just the rows used by this job, including right padding."""
    from capture import np, torch, poll
    assert span.shape == (config.vocab_size, config.hidden_size)
    tokens, inverse = np.unique(ids.numpy(), return_inverse=True)
    assert 0 <= tokens[0] <= tokens[-1] < config.vocab_size
    table = np.empty((len(tokens), config.hidden_size), dtype="<u2")
    stride = 2 * config.hidden_size
    with span.path.open("rb") as f:
        for token, row in zip(tokens, table):
            poll()
            f.seek(span.offset + int(token)*stride)
            count = f.readinto(row)
            assert count == stride
    rows = torch.from_numpy(inverse.reshape(64, 64))
    return torch.from_numpy(table).view(torch.bfloat16).float()[rows]


def load_block(config, index, prefix, i):
    from capture import np, torch, poll
    from transformers.models.qwen2.modeling_qwen2 import Qwen2DecoderLayer
    with torch.device("meta"):
        block = Qwen2DecoderLayer(config, i)
    block.to_empty(device="cpu").eval().requires_grad_(False)
    prefix = f"{prefix}.{i}."
    state = block.state_dict()
    assert {prefix+k for k in state} == {k for k in index if k.startswith(prefix)}
    # Convert directly into the one CPU layer, with at most 8 MiB of BF16 scratch.
    scratch = np.empty(1 << 22, dtype="<u2")
    for name, dest in state.items():
        span = index[prefix+name]
        assert dest.shape == span.shape and dest.is_contiguous() and dest.dtype == torch.float32
        with span.path.open("rb") as f:
            f.seek(span.offset)
            for chunk in dest.view(-1).split(len(scratch)):
                poll()
                src = scratch[:chunk.numel()]
                count = f.readinto(src)
                assert count == src.nbytes
                chunk.copy_(torch.from_numpy(src).view(torch.bfloat16))
            if span.path.parent == Path("inputs/qwen7"):
                stat = os.fstat(f.fileno())
                assert stat.st_uid == os.getuid() and stat.st_nlink == 1
                os.posix_fadvise(f.fileno(), span.offset, 2 * dest.numel(), os.POSIX_FADV_DONTNEED)
    return block


def attention(config, sample):
    from capture import torch
    from transformers.models.qwen2.modeling_qwen2 import Qwen2RotaryEmbedding, create_causal_mask
    # The pinned models use full attention and default RoPE. Their no-cache
    # masks and rotations depend on positions, shape and dtype, not token values.
    assert set(config.layer_types) == {"full_attention"}
    assert config.rope_parameters["rope_type"] == "default"
    pos = torch.arange(64).unsqueeze(0)
    mask = create_causal_mask(config=config, inputs_embeds=sample, attention_mask=None,
                              past_key_values=None, position_ids=pos)
    expected = torch.full((64, 64), torch.finfo(torch.float32).min).triu(1)
    assert mask.dtype == torch.float32 and torch.equal(mask, expected.expand(4, 1, 64, 64))
    return dict(position_embeddings=Qwen2RotaryEmbedding(config).eval()(sample, pos),
                position_ids=pos, attention_mask=mask, past_key_values=None, use_cache=False)


def forward(block, i, layout, h, last, kwargs):
    from capture import bf16_bits, np, poll, torch
    banks = {key(i, group): np.empty((64, k), dtype="<u2") for _, group, _, k in layout.values()}
    handles = []

    def hook(name):
        _, group, m, k = layout[name]

        def read(module, args):
            poll()
            x = args[0]
            assert x.shape == (4, 64, k) and x.dtype == torch.float32
            assert module.weight.shape == (m, k) and module.weight.dtype == torch.float32
            assert name not in seen
            seen.add(name)
            bits = bf16_bits(x[torch.arange(4), last[j:j+4]])
            dest = banks[key(i, group)][j:j+4]
            if group in active:
                assert np.array_equal(bits, dest)
            else:
                dest[:] = bits
                active.add(group)
        return read

    try:
        for name, (path, *_) in layout.items():
            op = block.get_submodule(path+"."+name)
            handles.append(op.register_forward_pre_hook(hook(name)))
        for j in range(0, 64, 4):
            poll()
            seen, active = set(), set()
            batch = h[j:j+4]
            result = block(batch, **kwargs)
            assert result.shape == batch.shape and result.dtype == torch.float32
            assert seen == set(layout) and len(active) == 4
            batch.copy_(result)
    finally:
        for handle in handles:
            handle.remove()
    return banks


@contextmanager
def durable(path, replace=False):
    """Publish only complete files. Only our private slots and pointer can rotate."""
    with NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        yield tmp
        tmp.flush()
        os.fsync(tmp.fileno())
    if replace:
        os.replace(tmp.name, path)
    else:
        os.link(tmp.name, path)
        os.unlink(tmp.name)
    fd = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def write_json(path, obj, replace=False):
    with durable(path, replace) as f:
        f.write((json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode())


class Ledger:
    """Account committed prefixes. run.sh logs also cover any interrupted suffix."""
    def __init__(self):
        self.last = START
        self.ns = Counter()
        self.first = 0
        self.previous = []

    def mark(self, stage):
        end = now()
        self.ns[stage] += end-self.last
        self.last = end

    def segments(self, done):
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return self.previous + [dict(start_layer=self.first, completed=done,
                                     ns=dict(self.ns), peak_kib=peak)]


def hidden_digest(raw, width):
    from capture import np
    assert raw.shape == (64, 64, width) and raw.dtype == np.dtype("<f4")
    assert raw.flags.c_contiguous and np.isfinite(raw).all()
    return sha256(memoryview(raw).cast("B")).hexdigest()


def read_banks(archive, hashes, done, layout):
    from capture import digest
    shapes = {key(i, group): (64, k) for i in range(done) for _, group, _, k in layout.values()}
    assert shapes.keys() == hashes.keys()
    arrays = {}
    for k, shape in shapes.items():
        a = archive[k]
        assert a.shape == shape and digest(a) == hashes[k]
        arrays[k] = a
    return arrays


def slot(work, done):
    return work/f"slot{done%2}.npz"


def restore(work, state, layout):
    from capture import np, torch
    path = slot(work, state["done"])
    assert not path.is_symlink()
    with np.load(path, allow_pickle=False) as archive:
        assert sorted(archive.files) == sorted(["hidden", *state["banks"]])
        raw = archive["hidden"]
        assert hidden_digest(raw, layout["q_proj"][3]) == state["hidden"]
        banks = read_banks(archive, state["banks"], state["done"], layout)
        return torch.from_numpy(raw).clone(), banks


def commit(marker, state):
    from capture import nd
    write_json(marker, dict(state=state, sha256=nd.fingerprint(state)), replace=True)


def resume_state(marker, job, depth):
    from capture import nd
    assert not marker.is_symlink()
    obj = json.loads(marker.read_bytes())
    state = obj["state"]
    assert obj["sha256"] == nd.fingerprint(state)
    assert state["job"] == job and 0 <= state["done"] <= depth
    return state


def validation_receipt(meta, expected):
    from capture import nd
    fields = ("scripts", "torch", "transformers", "numpy", "hf_source")
    for path in sorted(Path("receipts").glob("qwen-prior-*.json")):
        if path.is_symlink():
            continue
        old = json.loads(path.read_bytes())
        if (old.get("model") == "qwen" and old.get("cohort") == "prior"
                and old.get("banks") == expected and old.get("verified_prior_banks") == 96
                and all(old[k] == meta[k] for k in fields)):
            return nd.digest(path)
    raise RuntimeError("First validate the same streamed implementation on qwen prior")


def run(args, clock):
    import capture as cap
    from capture import nd, np, poll, torch, transformers
    from transformers.models.qwen2 import modeling_qwen2 as q2
    from transformers import masking_utils
    tag, population = args.model, args.cohort
    depth, prefix, layout = LAYOUT[tag]
    stem = f"{tag}-{population}-{args.attempt}"
    work = Path("inputs")/f".{stem}.stream"
    marker = work/"progress.json"
    path, receipt = Path(f"inputs/{stem}.npz"), Path(f"receipts/{stem}.json")
    assert not receipt.exists() and not receipt.is_symlink() and not path.is_symlink()
    assert not path.exists() or args.resume
    assert not work.is_symlink()
    assert torch.get_num_threads() == torch.get_num_interop_threads() == 1
    assert nd.PAD == 151643 and nd.LIMIT == 64
    clock.mark("process_setup")
    poll()
    meta = dict(model=tag, cohort=population, attempt=args.attempt,
                scripts={f: nd.digest(HERE/f) for f in SCRIPTS},
                torch=torch.__version__, transformers=transformers.__version__, numpy=np.__version__,
                hf_source={m.__name__: nd.digest(m.__file__) for m in (q2, masking_utils)})
    expected = json.loads((HERE/"qwen-pins.json").read_bytes())["validation"]
    assert len(expected) == 96
    if tag == "qwen7":
        meta["prior_stream_receipt"] = validation_receipt(meta, expected)
    root, pins, revision = checked_inputs(tag)
    meta.update(checkpoint_pins=pins, revision=revision)
    clock.mark("check")
    data, meta["inputs"] = cap.prompts("qwen", population)
    ids, last, _ = nd.tensors(data)
    poll()
    clock.mark("prompt")

    config = q2.Qwen2Config.from_pretrained(root, local_files_only=True)
    config._attn_implementation = "eager"
    config.use_cache = False
    config.dtype = torch.float32
    assert (config.num_hidden_layers, config.hidden_size, config.intermediate_size) == (
        depth, layout["q_proj"][3], layout["up_proj"][2])
    index = tensor_index(root, pins)
    meta.update(forward_dtypes={k: str(torch.float32) for k in layout},
                stored_dtypes={k: "BF16" for k in layout})
    job = nd.fingerprint(meta)
    clock.mark("model")

    work.mkdir(mode=0o700, exist_ok=args.resume)
    if marker.exists():
        assert args.resume
        state = resume_state(marker, job, depth)
    else:
        assert not any(work.glob("slot*.npz"))
        state = dict(job=job, done=0, banks={}, segments=[])
        commit(marker, state)
    assert not path.exists() or state["done"] == depth
    clock.first, clock.previous = state["done"], state["segments"]
    hashes = state["banks"]
    if clock.first:
        h, arrays = restore(work, state, layout)
        print("verified restart", stem, clock.first, flush=True)
    clock.mark("resume" if args.resume else "checkpoint")
    if not clock.first:
        h, arrays = embedding(index["model.embed_tokens.weight"], ids, config), {}
    kwargs = attention(config, h[:4])
    clock.mark("model")
    stop = args.stop_after or depth
    assert clock.first < stop or clock.first == stop == depth

    for i in range(clock.first, stop):
        poll()
        block = load_block(config, index, prefix, i)
        clock.mark("model")
        with torch.inference_mode():
            layer = forward(block, i, layout, h, last, kwargs)
        del block
        gc.collect()
        clock.mark("forward")
        new = {k: cap.digest(a) for k, a in layer.items()}
        assert len(new) == len(set(new.values())) == 4
        if args.check_prior:
            assert all(expected[k] == v for k, v in new.items()), f"prior mismatch in layer {i}"
        hashes.update(new)
        arrays.update(layer)
        state.update(done=i+1, hidden=hidden_digest(h.numpy(), config.hidden_size))
        # Overwrite only the inactive slot. Check every byte of the hidden state
        # and all accumulated banks before switching the durable pointer.
        with durable(slot(work, i+1), replace=True) as f:
            np.savez(f, hidden=h.numpy(), **arrays)
        h, arrays = restore(work, state, layout)
        clock.mark("checkpoint")
        state["segments"] = clock.segments(i+1)
        commit(marker, state)
        print("verified layer", stem, i+1, depth, (now()-START)/1e9, flush=True)
        clock.mark("checkpoint")
    poll(force=True)
    if stop < depth:
        print("paused", stem, stop, "layers, no final receipt", flush=True)
        return

    assert len(hashes) == 4*depth
    if args.check_prior:
        assert hashes == expected
        meta["verified_prior_banks"] = len(hashes)
    if not path.exists():
        with durable(path) as f:
            np.savez(f, **dict(sorted(arrays.items())))
    with np.load(path, allow_pickle=False) as archive:
        assert sorted(archive.files) == sorted(hashes)
        read_banks(archive, hashes, depth, layout)
    meta.update(banks=hashes, file=nd.digest(path), bytes=path.stat().st_size,
                unique_bytes=sum(a.nbytes for a in arrays.values()))
    poll(force=True)
    clock.mark("write_verify")
    segments = clock.segments(depth)
    elapsed = Counter()
    for segment in segments:
        elapsed.update(segment["ns"])
    meta.update(segments=segments, ns=elapsed, total_ns=sum(elapsed.values()),
                peak_kib=max(s["peak_kib"] for s in segments))
    write_json(receipt, meta)
    print("captured", stem, len(hashes), meta["unique_bytes"], meta["file"],
          meta["total_ns"]/1e9, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=LAYOUT)
    parser.add_argument("cohort", choices=PAIRS)
    parser.add_argument("attempt", type=int)
    parser.add_argument("--check-prior", action="store_true", help="require all 96 original qwen digests")
    parser.add_argument("--resume", action="store_true", help="verify and resume this attempt")
    parser.add_argument("--stop-after", type=int, help="pause at this many completed layers")
    args = parser.parse_args()
    if args.check_prior != (args.model == "qwen" and args.cohort == "prior"):
        parser.error("use --check-prior exactly for qwen prior")
    if args.stop_after is not None and not 1 <= args.stop_after <= LAYOUT[args.model][0]:
        parser.error("invalid stop layer")
    assert resource.getrlimit(resource.RLIMIT_AS)[0] == 16 << 30 and os.nice(0) >= 15
    assert os.environ["CUDA_VISIBLE_DEVICES"] == "" and os.environ["HF_HUB_OFFLINE"] == "1"
    run(args, Ledger())
