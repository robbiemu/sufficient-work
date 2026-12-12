"""One native CUDA SmolLM3 trajectory, with three greedy windows and a carried cache."""
import argparse
import json
import sys
import time
from importlib.metadata import version
from pathlib import Path

import numpy as np

PANEL = Path("artifacts/kv-cache-reuse/rolling-generalization")
sys.path.insert(0, str(PANEL / "capture"))
import capture_native as cap

mx = cap.mx
TARGETS = (16384, 32768, 65536)
STREAM_SHA = "657b02ce53d8a53c66bc7a298563939f8e6b3304fe21ca7462cc40cfa4dcc08c"


def available():
    raw = Path("/proc/meminfo").read_text()
    return int(raw.split("MemAvailable:")[1].split()[0]) * 1024


def memory_guard(required=6500000000):
    if available() < required:
        raise MemoryError("insufficient free memory for a shared Spark")


def run(folder, stream_path, target, smoke):
    if not __debug__:
        raise RuntimeError("assertions required")
    spec = json.loads((PANEL / "capture-manifests/raw/smollm3/pg19-65536/manifest.json").read_bytes())
    for name, expected in spec["checkpoint_sha256"].items():
        assert cap.fhash(folder / name) == expected
    stream = np.load(stream_path, allow_pickle=False)
    assert cap.digest(stream) == STREAM_SHA and stream.dtype == np.dtype("<u4")
    memory_guard(17000000000)
    mx.set_default_device(mx.gpu)
    mx.set_cache_limit(200000000)
    mx.set_memory_limit(13700000000)
    sdpa = mx.fast.scaled_dot_product_attention

    def fused(q, k, v, scale, mask):
        return sdpa(q, k, v, scale=scale, mask=mask, force_fused=True)

    mx.fast.scaled_dot_product_attention = fused
    model = cap.Decoder(folder)
    assert model.layers == 36 and model.kind == "smollm3"
    cos, sin = model.factors(65472)
    mx.eval(cos, sin)
    start = time.monotonic()
    cache = [None] * model.layers
    visible = source = 0
    tokens = []
    windows = []
    sample = []
    qs = []
    prefix_k = prefix_v = None
    print("weights verified", len(stream), "available", available(), flush=True)

    def append(batch, capture=False):
        nonlocal visible
        count = len(batch)
        end = visible + count
        x = model.weights["model.embed_tokens.weight"][mx.array(batch, dtype=mx.int32)]
        for layer in range(model.layers):
            q, k, v = model.operands(layer, x, cos[visible:end], sin[visible:end])
            if visible:
                old = cache[layer]
                k, v = mx.concatenate((old[0], k), axis=2), mx.concatenate((old[1], v), axis=2)
            assert k.shape[2] == v.shape[2] == end
            x = model.next_hidden(layer, x, q, k, v)
            mx.eval(x, k, v)
            cache[layer] = k, v
            if layer == 17 and capture:
                assert count == 1
                sample.append(cap.bits(q[0, :4, 0, :]).copy())
        visible = end
        tokens.extend(map(int, batch))
        return int(mx.argmax(model.logits(x)).item())

    for nominal in TARGETS:
        begin = nominal - 448
        assert visible < begin
        while visible < begin:
            memory_guard()
            count = min(1024, begin - visible)
            next_id = append(stream[source:source + count])
            source += count
            if visible % 8192 == 0 or visible == begin:
                print("prefill", nominal, visible, "active", mx.get_active_memory(),
                      "available", available(), "elapsed", round(time.monotonic()-start, 2), flush=True)
        sample.clear()
        generated = []
        for step in range(8 if smoke else 384):
            if step % 16 == 0:
                memory_guard()
            generated.append(next_id)
            next_id = append([next_id], capture=True)
            if (step + 1) % 128 == 0:
                print("decode", nominal, step + 1, "active", mx.get_active_memory(),
                      "available", available(), "elapsed", round(time.monotonic()-start, 2), flush=True)
        if smoke:
            print("smoke", generated, "peak", mx.get_peak_memory(), flush=True)
            return
        # Inspect the already maintained cache. The next block consumes this
        # prefix verbatim, including every previous generated token.
        kw, vw = (cap.bits(z[0, 0]).copy() for z in cache[17])
        assert kw.shape == vw.shape == (nominal-64, 128)
        if prefix_k is not None:
            assert np.array_equal(kw[:len(prefix_k)], prefix_k)
            assert np.array_equal(vw[:len(prefix_v)], prefix_v)
        prefix_k, prefix_v = kw, vw
        qwords = np.stack(sample)
        qs.append(qwords)
        windows.append(dict(nominal=nominal, visible=visible, source_count=source,
                            generated_ids=generated, query_begin=begin, q_sha256=cap.digest(qwords),
                            k_sha256=cap.digest(kw), v_sha256=cap.digest(vw)))
        print("window", nominal, windows[-1]["q_sha256"], flush=True)
        mx.clear_cache()
    assert source == len(stream) and visible == len(tokens) == 65472
    target.mkdir(exist_ok=True, parents=True)
    arrays = dict(q=np.stack(qs), k=kw, v=vw, tokens=np.array(tokens, "<u4"))
    file = target / "nested.npz"
    cap.atomic(file, lambda f: np.savez(f, **arrays))
    cap.json_out(target / "nested.json", dict(
        history="SmolLM3 PG-19 book 55871, three greedy blocks with teacher-forced text between",
        layer=17, kv_group=0, prefill_chunk=1024, stream_sha256=STREAM_SHA,
        model_files_sha256=spec["checkpoint_sha256"], mlx=version("mlx"), numpy=np.__version__,
        windows=windows, archive_sha256=cap.fhash(file),
        array_sha256={key: cap.digest(value) for key, value in arrays.items()}))
    print("nested", cap.fhash(file), "peak", mx.get_peak_memory(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", type=Path)
    p.add_argument("stream", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--smoke", action="store_true")
    args = p.parse_args()
    run(args.model, args.stream, args.out, args.smoke)
