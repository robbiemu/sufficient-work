"""Read only block-zero routed expert weights from the published FP8 checkpoint."""

import json
from pathlib import Path
import sys

from fetch import LAYER, digest, fetch, header

FP8 = "96ea0a8503cae69ab63ba4710bce595e50d2998e"
BASE = f"https://huggingface.co/Qwen/Qwen4-35B-A3B-FP8/resolve/{FP8}/"
PINS = {
    "config.json": "fd8c8182b75563f52bec557fabaa54b451dbb2a34ae80e2d641cf1c3ea51e70f",
    "model.safetensors.index.json": "2b2c439ee21216b63d9fb49fe214c37f527077f4b40454a34c6e87ced12c0d28",
}
HEADERS = {
    11: "c65af3784d892c5c867f578ea1942c79ca99b9de9d28feb8a817703e1fe091b0",
    12: "8f7daffbfb11eb39890ac4d5143fd604d06692d28f081130cdb6859cad72b7c7",
}
PREFIX = LAYER + "mlp.experts."


def main(root):
    root.mkdir(exist_ok=True)
    for key, sha in PINS.items():
        p = root / key
        if not p.is_file():
            fetch(BASE + key, p)
        if digest(p) != sha:
            raise ValueError(key)
    weights = json.loads((root / "model.safetensors.index.json").read_text())["weight_map"]
    if json.loads((root / "config.json").read_text())["quantization_config"]["weight_block_size"] != [
        128,
        128,
    ]:
        raise ValueError("scale convention changed")
    summary = {}
    for index, keys in ((11, ("gate", "up")), (12, ("down",))):
        shard = f"model-{index:05d}-of-00033.safetensors"
        offset, entries, sha = header(root, BASE + shard)
        if sha != HEADERS[index]:
            raise ValueError("header changed")
        slices = []
        for expert in range(256):
            for name in keys:
                shape = [2048, 512] if name == "down" else [512, 2048]
                for key, dims, dtype, length in (
                    ("weight", shape, "F8_E4M3", 1 << 20),
                    ("weight_scale_inv", [n // 128 for n in shape], "F32", 256),
                ):
                    k = f"{PREFIX}{expert}.{name}_proj.{key}"
                    entry = entries[k]
                    lo, hi = entry["data_offsets"]
                    if (weights[k], entry["shape"], entry["dtype"], hi - lo) != (
                        shard,
                        dims,
                        dtype,
                        length,
                    ):
                        raise ValueError(k)
                    slices.append((lo, hi, k))

        # Coalesce adjacent tensor ranges to avoid thousands of requests.
        spans = []
        for lo, hi, _ in sorted(slices):
            if spans and spans[-1][1] == lo:
                spans[-1][1] = hi
            else:
                spans.append([lo, hi])
        print(shard, len(slices), "tensors", len(spans), "contiguous ranges", flush=True)
        for i, (lo, hi) in enumerate(spans):
            path = root / f"{index}-{i}.bin"
            if not path.is_file() or path.stat().st_size != hi - lo:
                temp = root / "weights.tmp"
                with temp.open("wb") as out:
                    part = root / "block.tmp"
                    for start in range(lo, hi, 32 << 20):
                        fetch(BASE + shard, part, (offset + start, offset + min(hi, start + (32 << 20))))
                        with part.open("rb") as src:
                            for b in iter(lambda: src.read(1 << 20), b""):
                                out.write(b)
                temp.replace(path)
            summary[path.name] = dict(sha256=digest(path), offset=lo, stop=hi)
        # Preserve the verified header bytes for direct mmap indexing.
        (root / "header.tmp").replace(root / f"{index}.json")
    target = root / "fp8.json"
    target.write_text(
        json.dumps(
            dict(revision=FP8, metadata=PINS, headers=HEADERS, ranges=summary), sort_keys=True, indent=2
        )
        + "\n"
    )
    print(digest(target))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
