"""Ask Linux to reclaim clean pages of this run's completed private tapes only."""
import hashlib
import json
import os
from pathlib import Path
import re
import stat
import sys
from time import perf_counter

DRIVER = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def advise(record,root=None,send=None):
    start = perf_counter()
    assert record["stage"]=="final" and 0 <= record["idx"] < 26
    if not record["retention"]["kept"]:
        return
    key = record["chunks"]["key"]
    assert re.fullmatch(r"[0-9a-f]{64}",key)
    if root is None:
        root = Path.cwd()/"partial"
    folder = root/("chunks-"+key)
    assert folder.resolve(strict=True)==folder and not (folder.stat().st_mode & 0o077)
    paths = []
    for i in range(16):
        marker = folder/f"full-{i:02d}"
        assert marker.resolve(strict=True)==marker and marker.is_file()
        leaf = json.loads(marker.read_bytes())["area"]
        assert re.fullmatch(r"slice-[A-Za-z0-9_-]+",leaf)
        for name in ("factors","others.npz"):
            p = folder/leaf/name
            assert p.resolve(strict=True)==p and p.is_file() and p.stat().st_nlink==1
            paths.append(p)
    assert len(set(paths))==32
    total = 0
    for p in paths:
        with p.open("rb") as f:
            info = os.fstat(f.fileno())
            assert stat.S_ISREG(info.st_mode) and info.st_uid==os.getuid() and info.st_nlink==1
            if send is None:
                os.posix_fadvise(f.fileno(),0,0,os.POSIX_FADV_DONTNEED)
            else:
                send(f)
            total += info.st_size
    assert 0 < total <= record["retention"]["bytes"]
    print("private_advice",record["idx"],total,round(perf_counter()-start,6),DRIVER,flush=True)


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    if sys.argv[1:] == ["completed"]:
        for path in sorted(Path("receipt").glob("final-??.json")):
            assert path.resolve(strict=True)==Path.cwd()/path
            advise(json.loads(path.read_bytes()))
        return
    import night_layers as layers
    keep = layers.night_exact.keep
    original = keep.retain

    def after_receipt(dest,record):
        original(dest,record)
        advise(record)

    keep.retain = after_receipt
    layers.main()


if __name__=="__main__":
    main()
