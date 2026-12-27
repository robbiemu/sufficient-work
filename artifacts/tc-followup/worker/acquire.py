"""Acquire only the public, revision-pinned selection files into an empty worker directory.

No Hugging Face client, account or bearer credentials. Load all model inputs separately,
offline, only after all file sizes and checksums have been verified. No remote code.
"""
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter
import urllib.request
import urllib.error

from night_guard import poll


def files():
    pins = json.loads(Path(__file__).with_name("public.json").read_text())
    for repository, data in pins.items():
        model = repository == "EleutherAI/pythia-70m-deduped"
        root = "https://huggingface.co/" + ("" if model else "datasets/")
        for path, (length, hexdigest) in data["files"].items():
            url = root + repository + "/resolve/" + data["revision"] + "/" + path
            target = Path("inputs")/("checkpoint" if model else repository.split("/")[1])/path
            if ".." in target.parts or target.is_absolute():
                raise ValueError("invalid destination")
            yield target, url, length, hexdigest


def fetch():
    out = {}
    for path, url, length, expected in files():
        poll(force=True)
        start = perf_counter()
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            tmp = path.with_suffix(path.suffix + ".part")
            if tmp.is_file() and not tmp.is_symlink():
                tmp.unlink()
            try:
                with urllib.request.urlopen(url, timeout=45) as r, tmp.open("xb") as f:
                    if not r.geturl().startswith("https://"):
                        raise ValueError("non-HTTPS endpoint")
                    while block := r.read(1 << 20):
                        poll()
                        f.write(block)
                        if f.tell() > length:
                            raise ValueError("unexpected size")
            except urllib.error.URLError as exc:
                raise RuntimeError((path.name, type(exc).__name__, getattr(exc, "code", None))) from None
            if tmp.stat().st_size != length:
                raise ValueError("incomplete file")
            tmp.rename(path)
        assert path.is_file() and not path.is_symlink() and path.stat().st_size == length
        h = sha256()
        with path.open("rb") as f:
            while b := f.read(1 << 20):
                h.update(b)
        assert expected == "-" or h.hexdigest() == expected
        out[str(path)] = [length, h.hexdigest()]
        print("verified", path.name, length, round(perf_counter()-start, 4), flush=True)
    with Path("receipts/public-files.json").open("x") as f:
        json.dump(out, f, sort_keys=True, indent=2)
        f.write("\n")


if __name__ == "__main__":
    assert __debug__
    fetch()
