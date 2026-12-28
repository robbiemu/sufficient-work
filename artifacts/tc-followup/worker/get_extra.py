"""Pinned public files for the transfer and replication. No hub account or code."""
from hashlib import sha256
import argparse
import json
from pathlib import Path
from time import perf_counter
from urllib.request import urlopen

from night_guard import poll

MMLU = "c30699e8356da336a370243923dbaf21066bb9fe"
SPLITS = {
    "dev": (76504, "2b19bde1ed8ca6b482fb283abc90e8e0d9d228947029c0b91795d64b28b3bc3f"),
    "test": (3504718, "74a41822ce7d3def56e1682f958469c04642a5336a5ce912fa375fdb90fb25d7"),
    "validation": (408449, "66cdf0b090ccb657d18d13cd81e31fdc55c3467da9642ffb178653268a97c8ef"),
}


def items(kind):
    if kind == "mmlu":
        for split, (size, digest) in SPLITS.items():
            url = ("https://huggingface.co/datasets/cais/mmlu/resolve/"
                   +MMLU+f"/all/{split}-00000-of-00001.parquet")
            yield Path("inputs", f"mmlu-{split}.parquet"), url, size, digest
        return
    raw = Path(__file__).with_name("transfer.json").read_bytes()
    assert sha256(raw).hexdigest() == "1d6be3af878a7c25971c44be921234038f889fa4f326c4067aa8f16bd2fc23e8"
    for repo, spec in json.loads(raw).items():
        model = repo.startswith("EleutherAI/")
        host = "https://huggingface.co/"+("" if model else "datasets/")
        home = Path("inputs", "larger" if model else repo.split("/")[-1])
        for filename, (n, digest) in spec["files"].items():
            path = home / filename
            assert path.is_relative_to("inputs") and ".." not in path.parts
            yield path, host+repo+"/resolve/"+spec["revision"]+"/"+filename, n, digest


def verify(path, n, digest):
    assert path.is_file() and not path.is_symlink() and path.stat().st_size == n
    h = sha256()
    with path.open("rb") as f:
        while piece := f.read(1 << 20):
            poll()
            h.update(piece)
    assert h.hexdigest() == digest


def ensure(kind, download=False):
    t = perf_counter()
    out = {}
    for path, url, n, digest in items(kind):
        poll()
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists() and download:
            tmp = path.with_suffix(path.suffix+".part")
            assert not tmp.is_symlink()
            try:
                with urlopen(url, timeout=18) as r, tmp.open("wb") as f:
                    assert r.geturl().startswith("https://")
                    while piece := r.read(1 << 20):
                        poll()
                        f.write(piece)
                        assert f.tell() <= n
            except Exception as exc:
                raise RuntimeError((path.name, type(exc).__name__, getattr(exc, "code", None))) from None
            verify(tmp, n, digest)
            assert not path.exists()
            tmp.rename(path)
        verify(path, n, digest)
        out[str(path)] = [n, digest]
    if kind == "transfer":
        assert Path("inputs/larger/tokenizer.json").read_bytes() == Path(
            "inputs/checkpoint/tokenizer.json").read_bytes()
    print("inputs verified", kind, len(out), sum(z[0] for z in out.values()), perf_counter()-t,
          flush=True)
    return out


if __name__ == "__main__":
    assert __debug__
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=("transfer", "mmlu"))
    params = ap.parse_args()
    poll(force=True)
    ensure(params.kind, True)
