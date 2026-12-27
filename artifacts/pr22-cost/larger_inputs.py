"""Read only pinned public Qwen2.5-7B files over HTTPS. No remote code."""
import argparse
import json
import os
from pathlib import Path
from time import perf_counter
from urllib.request import Request, urlopen

from night_guard import poll
from prepare import verify

FILES = json.loads(Path(__file__).with_name("qwen7.json").read_bytes())
ROOT = Path("inputs/qwen7")


def obtain(name, size, expected, download):
    start = perf_counter()
    assert Path(name).name == name
    path = ROOT / name
    tmp = path.with_suffix(path.suffix + ".part")
    poll(force=True)
    if not path.exists() and download:
        assert not path.is_symlink() and not tmp.is_symlink()
        known = tmp.stat().st_size if tmp.exists() else 0
        assert known <= size
        if known != size:
            src = f"https://huggingface.co/{FILES['repo']}/resolve/{FILES['revision']}/{name}"
            req = Request(src, headers={"Range":f"bytes={known}-"} if known else {})
            try:
                with urlopen(req, timeout=15) as response:
                    assert response.geturl().startswith("https://")
                    if known:
                        assert response.status == 206
                        assert response.headers["Content-Range"] == f"bytes {known}-{size-1}/{size}"
                    with tmp.open("ab" if known else "xb") as f:
                        while chunk := response.read(1 << 20):
                            poll()
                            f.write(chunk)
                            assert f.tell() <= size
            except Exception as exc:
                raise RuntimeError((name, type(exc).__name__, getattr(exc, "code", None))) from None
        verify(tmp, size, expected)
        os.link(tmp, path)
        tmp.unlink()
    else:
        verify(path, size, expected)
    poll(force=True)
    print(name, size, expected, round(perf_counter()-start, 4), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--one", choices=FILES["files"])
    opts = parser.parse_args()
    ROOT.mkdir(exist_ok=True)
    assert not ROOT.is_symlink()
    for name, (size, digest) in FILES["files"].items():
        if opts.one in (None, name):
            obtain(name, size, digest, opts.download)
