"""Download the five public Pythia files at recorded revisions. Never load pickles."""
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter
from urllib.request import urlopen
from urllib.error import URLError

from night_guard import poll


def pins():
    f = Path(__file__).with_name("pythia.json").read_bytes()
    assert sha256(f).hexdigest() == "d376d9b94ff937e0215354193bf489c16d28637c04b57e347349cd7c0b93acba"
    return json.loads(f)


def verify_file(name):
    cfg = pins()[name]
    p = Path("checkpoints", name+".safetensors")
    assert p.stat().st_size == cfg["bytes"] and p.is_file() and not p.is_symlink()
    digest = sha256()
    with p.open("rb") as f:
        while block := f.read(1 << 20):
            poll()
            digest.update(block)
    assert digest.hexdigest() == cfg["sha256"]
    return p


def main():
    poll(force=True)
    for name, cfg in pins().items():
        poll(force=True)
        t0 = perf_counter()
        p = Path("checkpoints", name+".safetensors")
        p.parent.mkdir(exist_ok=True)
        if not p.exists():
            url = ("https://huggingface.co/EleutherAI/pythia-70m-deduped/resolve/"
                   + cfg["revision"] + "/model.safetensors")
            tmp = p.with_suffix(".part")
            assert not tmp.is_symlink()
            try:
                with urlopen(url, timeout=20) as r, tmp.open("wb") as f:
                    assert r.geturl().startswith("https://")
                    while block := r.read(1 << 20):
                        poll()
                        f.write(block)
                        assert f.tell() <= cfg["bytes"]
            except URLError as exc:
                raise RuntimeError((name, type(exc).__name__, getattr(exc, "code", None))) from None
            assert tmp.stat().st_size == cfg["bytes"]
            tmp.rename(p)
        assert verify_file(name) == p
        print("verified", name, cfg["bytes"], perf_counter()-t0, flush=True)


if __name__ == "__main__":
    assert __debug__
    main()
