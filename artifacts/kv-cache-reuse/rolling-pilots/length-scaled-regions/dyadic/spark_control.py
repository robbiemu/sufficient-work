"""Regenerate the separate SmolLM3 CUDA calibration archive on the Spark.

Preserve the exact teacher-forced shape of the original control. Calibration
consumes only prefill K and prefill Q at stride 16. The archive contains extra
arrays for auditing cross-backend differences.
"""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

import numpy as np

PANEL = Path("artifacts/kv-cache-reuse/rolling-generalization")
sys.path.insert(0, str(PANEL/"capture"))
import capture_native as cap
from calibrate import CONTROL

mx = cap.mx


def memory_check():
    available = int(Path("/proc/meminfo").read_text().split("MemAvailable:")[1].split()[0])
    if available < 7_000_000:
        raise MemoryError("insufficient available memory on shared Spark")


def parameters(folder):
    for path in sorted(folder.glob("*.safetensors")):
        with path.open("rb") as f:
            size = int.from_bytes(f.read(8), "little")
            info = json.loads(f.read(size))
        for key, value in info.items():
            if key.startswith("__"):
                continue
            assert value["dtype"] == "BF16"
            yield key, np.memmap(path, mode="r", offset=8+size+value["data_offsets"][0],
                                 shape=tuple(value["shape"]), dtype="<u2")


def capture(folder, prefill, output):
    spec = json.loads((PANEL/"capture-manifests/raw/smollm3/pg19-65536/manifest.json").read_bytes())
    for name, expected in spec["checkpoint_sha256"].items():
        assert cap.fhash(folder/name) == expected
    ids = np.load(prefill, allow_pickle=False)
    assert ids.shape == (65088,) and ids.dtype == np.dtype("<u4")
    assert cap.digest(ids) == spec["prefill_sha256_le_u32"]
    tokens = np.concatenate((ids, np.asarray(spec["generated_ids"][:128], dtype="<u4")))
    memory_check()
    mx.set_default_device(mx.gpu)
    mx.set_cache_limit(250_000_000)
    mx.set_memory_limit(5_600_000_000)

    # Reuse the pinned implementation while materializing one layer at a time.
    model = cap.Decoder.__new__(cap.Decoder)
    model.config = c = json.loads((folder/"config.json").read_bytes())
    model.kind, model.layers = c["model_type"], c["num_hidden_layers"]
    model.heads, model.groups, model.dim = 16, 4, 128
    model.rotary = c["no_rope_layers"]
    dims = np.arange(0, model.dim, 2, dtype=np.float32) / model.dim
    model.inv_freq = np.float32(1.)/np.float32(c["rope_theta"])**dims
    cos, sin = model.factors(len(tokens))
    sdpa = mx.fast.scaled_dot_product_attention

    def forced(q, k, v, scale, mask):
        return sdpa(q, k, v, scale=scale, mask=mask, force_fused=True)

    weights = dict(parameters(folder))
    x = mx.array(weights["model.embed_tokens.weight"][tokens]).view(mx.bfloat16)
    mx.eval(x, cos, sin)
    mx.fast.scaled_dot_product_attention = forced
    try:
        for layer in range(18):
            memory_check()
            model.weights = {key: mx.array(w).view(mx.bfloat16) for key, w in weights.items()
                             if key.startswith(f"model.layers.{layer}.")}
            q, k, v = model.operands(layer, x, cos, sin)
            mx.eval(q, k, v)
            print("layer", layer, "peak", mx.get_peak_memory(), flush=True)
            if layer == 17:
                arrays = dict(q=cap.bits(q[0, :4, -1]), k=cap.bits(k[0, 0]), v=cap.bits(v[0, 0]),
                              pre=cap.bits(q[0, :4, :len(ids):16].transpose(1, 0, 2)))
                cap.atomic(output, lambda f: np.savez(f, **arrays))
                print("archive", cap.fhash(output), flush=True)
                assert cap.fhash(output) == CONTROL
                return
            result = []
            for i in range(0, len(tokens), 4096):
                end = min(len(tokens), i+4096)
                y = model.next_hidden(layer, x[i:end], q[:, :, i:end], k[:, :, :end], v[:, :, :end])
                mx.eval(y)
                result.append(y)
            x = mx.concatenate(result, axis=0)
            mx.eval(x)
            del q, k, v, y, result
            mx.clear_cache()
    finally:
        mx.fast.scaled_dot_product_attention = sdpa


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    p = ArgumentParser(description=__doc__)
    p.add_argument("model", type=Path)
    p.add_argument("prefill", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    if args.out.exists():
        p.error("use a fresh archive path")
    capture(args.model, args.prefill, args.out)
