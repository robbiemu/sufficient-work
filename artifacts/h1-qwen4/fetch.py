"""Fetch public inputs into a private, disposable directory without credentials."""

import argparse
import hashlib
import json
import math
import re
import subprocess
import time
from pathlib import Path

REV = "c93e56b88723044caa5fb44d752795e41f7a0cc8"
HF = f"https://huggingface.co/Qwen/Qwen4-35B-A3B/resolve/{REV}/"
AG = "555590db4219b1243abb1918effd6a7425a2d75f"
FILES = {
    "news.csv": (
        f"https://raw.githubusercontent.com/mhjabreel/CharCnn_Keras/{AG}/data/ag_news_csv/test.csv",
        "521465c2428ed7f02f8d6db6ffdd4b5447c1c701962353eb2c40d548c3c85699",
    ),
    "python.tar.xz": (
        "https://www.python.org/ftp/python/3.12.10/Python-3.12.10.tar.xz",
        "07ab697474595e06f06647417d3c7fa97ded07afc1a7e4454c5639919b46eaea",
    ),
    "tokenizer.json": (
        HF + "tokenizer-compat/tokenizer.json",
        "acfb8b5f1aefe5b6705cb33f4bd82e0525efcd6c26658f26a15397696983262e",
    ),
    "config.json": (
        HF + "config.json",
        "14f1a7430d1af641c545ad54bff3c0541994dc5a8061cd58245ff6f484a0b1ba",
    ),
    "index.json": (
        HF + "model.safetensors.index.json",
        "0e83dee470bca51ebfd44394ac57cd7136e3ce497660af7c47c171348242e947",
    ),
}
BASE = "model.language_model."
LAYER = BASE + "layers.0."


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch(url, dest, bounds=None):
    flags = ["curl", "-q", "-fsSL", "--proto", "=https", "--max-time", "150"]
    if bounds:
        start, stop = bounds
        # Redirect bodies can be larger than the eight-byte safetensors prefix.
        flags += ["--range", f"{start}-{stop - 1}", "--max-filesize", str(max(1 << 20, stop - start))]
    else:
        flags += ["--max-filesize", str(64 << 20)]
    flags += ["-o", str(dest), "-w", "%{response_code} %{header_json}", url]
    for attempt in range(4):
        result = subprocess.run(flags, capture_output=True)
        if not result.returncode:
            code, headers = result.stdout.split(b" ", 1)
            if not bounds and code == b"200":
                return
            if bounds and code == b"206":
                content_range = json.loads(headers)["content-range"][0]
                if (
                    re.fullmatch(rf"bytes {start}-{stop - 1}/[0-9]+", content_range)
                    and dest.stat().st_size == stop - start
                ):
                    return
        time.sleep(2**attempt)
    raise RuntimeError(f"Failed download of {url} range {bounds}, curl {result.returncode}")


def header(root, url):
    part = root / "header.tmp"
    fetch(url, part, (0, 8))
    size = int.from_bytes(part.read_bytes(), "little")
    if not 0 < size < 8 << 20:
        raise ValueError("bad header size")
    fetch(url, part, (8, size + 8))
    return size + 8, json.loads(part.read_bytes()), digest(part)


def weights(root, router):
    weights = json.loads((root / "index.json").read_text())["weight_map"]
    headers, manifest = {}, {}
    for name, shard in sorted(weights.items()):
        if name != BASE + "embed_tokens.weight" and not name.startswith(LAYER):
            continue
        if ".mlp.experts." in name and not router:
            continue
        url = HF + shard
        if shard not in headers:
            headers[shard] = header(root, url)
        offset, entries, sha = headers[shard]
        spec = entries[name]
        lo, hi = (offset + n for n in spec["data_offsets"])
        length = math.prod(spec["shape"]) * {"F32": 4, "BF16": 2}[spec["dtype"]]
        if length != hi - lo or not 0 < length < 2 << 30:
            raise ValueError(name)
        dest = root / f"{name}.bin"
        if not dest.is_file() or dest.stat().st_size != length:
            print(name, length, flush=True)
            temp = root / "tensor.partial"
            block = root / "block.tmp"
            with temp.open("wb") as f:
                for start in range(lo, hi, 32 << 20):
                    fetch(url, block, (start, min(start + (32 << 20), hi)))
                    with block.open("rb") as src:
                        for chunk in iter(lambda: src.read(1 << 20), b""):
                            f.write(chunk)
            if temp.stat().st_size != length:
                raise ArithmeticError("short download")
            temp.replace(dest)
        manifest[name] = dict(spec, shard=shard, header_sha256=sha, sha256=digest(dest))
    path = root / ("routed_tensors.json" if router else "tensors.json")
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(len(manifest), "tensors", digest(path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--weights", choices=["shared", "routed"])
    args = parser.parse_args()
    args.root.mkdir(exist_ok=True, parents=True)
    for name, (url, expected) in FILES.items():
        path = args.root / name
        if not path.is_file():
            fetch(url, path)
        if digest(path) != expected:
            raise ValueError(f"file changed: {name}")
    if args.weights:
        weights(args.root, args.weights == "routed")
