"""Check pinned public inputs. This is the only data acquisition step."""
from hashlib import sha256
from pathlib import Path
from time import perf_counter
import argparse
import json
import urllib.request

from get_extra import MMLU, SPLITS
from night_guard import poll

BASE = Path(__file__).resolve().parent
PYTHIA = "EleutherAI/pythia-160m-deduped"


def specs():
    size, digest = SPLITS["validation"]
    yield ("mmlu-validation.parquet", size, digest,
           f"datasets/cais/mmlu/resolve/{MMLU}/all/validation-00000-of-00001.parquet")
    model = json.loads((BASE / "transfer.json").read_bytes())[PYTHIA]
    for name, (size, digest) in model["files"].items():
        yield "pythia/" + name, size, digest, f"{PYTHIA}/resolve/{model['revision']}/{name}"


def verify(path, size, expected):
    assert not path.is_symlink() and path.is_file() and path.stat().st_size == size
    result = sha256()
    with path.open("rb") as f:
        while chunk := f.read(1 << 20):
            poll()
            result.update(chunk)
    assert result.hexdigest() == expected


def acquire(download):
    for filename, size, expected, url in specs():
        begin = perf_counter()
        poll()
        path = Path("inputs") / filename
        path.parent.mkdir(exist_ok=True, parents=True)
        if download and not path.exists():
            import tempfile
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
                try:
                    with urllib.request.urlopen("https://huggingface.co/" + url, timeout=16) as response:
                        assert response.geturl().startswith("https://")
                        while chunk := response.read(1 << 20):
                            poll()
                            f.write(chunk)
                            assert f.tell() <= size
                except Exception as exc:
                    raise RuntimeError((filename, type(exc).__name__, getattr(exc, "code", None))) from None
            tmp = Path(f.name)
            verify(tmp, size, expected)
            assert not path.exists()
            tmp.rename(path)
        verify(path, size, expected)
        print(filename, size, expected, round(perf_counter()-begin, 4), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true")
    acquire(parser.parse_args().download)
