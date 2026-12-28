"""Populate a private CPU import path from two pinned wheel files. Never import remote model code."""
import io
from hashlib import sha256
import json
from pathlib import Path
import stat
import urllib.request
import zipfile
from night_guard import poll

PINS = [
    ("pyarrow", "24.0.0", "1617043b99bd33e5318ae18eb2919af09c71322ef1ca46566cdafc6e6712fb66", 45679394),
    ("regex", "2026.7.19", "93db40c8de0815baab96a06e08a984bac71f989d13bab789e382158c5d426797", 796708),
]


def main():
    poll(force=True)
    target = Path("compat")
    target.mkdir(exist_ok=True)
    assert target.is_dir() and not target.is_symlink()
    for lib, version, digest, size in PINS:
        with urllib.request.urlopen(f"https://pypi.org/pypi/{lib}/{version}/json", timeout=15) as req:
            candidates = json.load(req)["urls"]
        row, = [c for c in candidates if c["digests"]["sha256"] == digest and c["size"] == size]
        assert row["url"].startswith("https://files.pythonhosted.org/")
        with urllib.request.urlopen(row["url"], timeout=15) as req:
            assert req.geturl().startswith("https://files.pythonhosted.org/")
            data = req.read(size+1)
        assert len(data) == size and sha256(data).hexdigest() == digest
        with zipfile.ZipFile(io.BytesIO(data)) as jar:
            for member in jar.infolist():
                poll()
                assert not stat.S_ISLNK(member.external_attr >> 16)
                name = Path(member.filename)
                assert name.parts[0].startswith(lib) and ".." not in name.parts and not name.is_absolute()
                out = target / name
                if not member.is_dir():
                    assert out.resolve().is_relative_to(target.resolve())
                    if out.exists():
                        assert out.read_bytes() == jar.read(member)
                    else:
                        out.parent.mkdir(parents=True, exist_ok=True)
                        with out.open("xb") as f:
                            f.write(jar.read(member))
        print("verified", row["filename"], flush=True)


if __name__ == "__main__":
    assert __debug__
    main()
