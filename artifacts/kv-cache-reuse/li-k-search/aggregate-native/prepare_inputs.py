"""Download the prespecified, openly licensed CPython source panel."""

from hashlib import sha256
import json
from pathlib import Path
import urllib.request


HERE = Path(__file__).resolve().parent
BASE = "https://raw.githubusercontent.com/python/cpython/v3.12.0/"
SOURCES = ("Lib/ast.py", "Lib/asyncio/base_events.py")


def main():
    output = HERE / "capture"
    raw_dir = output / "sources"
    raw_dir.mkdir(parents=True, exist_ok=True)
    combined = []
    records = []
    for relative in (*SOURCES, "LICENSE"):
        target = raw_dir / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(BASE + relative, timeout=60) as response:
            raw = response.read()
        raw.decode("utf-8")
        target.write_bytes(raw)
        records.append({"path": relative, "url": BASE + relative,
                        "bytes": len(raw), "sha256": sha256(raw).hexdigest()})
        if relative in SOURCES:
            combined.extend([f"# Source: CPython v3.12.0/{relative}\n\n".encode("ascii"),
                             raw, b"\n\n"])
    text = b"".join(combined)
    (output / "cpython-v3.12.0.txt").write_bytes(text)
    record = {"source_order": list(SOURCES), "sources": records,
              "combined_bytes": len(text), "combined_sha256": sha256(text).hexdigest(),
              "license": "CPython upstream LICENSE retained in sources/LICENSE"}
    (output / "text-sources.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
