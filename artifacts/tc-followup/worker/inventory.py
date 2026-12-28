"""Check the collected numerical evidence against the final worker content list."""
from hashlib import file_digest,sha256
from pathlib import Path
from collections import Counter,defaultdict
import argparse
import gzip
import json
import re

X = Path(__file__).resolve().parents[1]


def digest(file):
    with file.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()


def import_list(file):
    groups = defaultdict(list)
    for folder in ("calibration","selection","span","frontier"):
        for path in (X/folder).rglob("*"):
            if path.suffix in (".json",".gz") and path.is_file() and not path.is_symlink():
                groups[(path.name,digest(path))].append(path)
    rows = {}
    data = file.read_bytes()
    for line in data.decode().splitlines():
        d,name = line.split("  ")
        assert re.fullmatch("[0-9a-f]{64}",d) and name not in rows
        assert re.fullmatch(r"receipts/[a-zA-Z0-9_./-]+\.(json|gz|cache)",name) and ".." not in name
        if name in ("receipts/frontier/fused.cache","receipts/frontier/separate.cache"):
            path = X/"frontier/tables"/(Path(name).stem+".txt.gz")
            assert sha256(gzip.decompress(path.read_bytes())).hexdigest()==d
        else:
            path, = groups[Path(name).name,d]
        rows[name] = str(path.relative_to(X))
    assert len(set(rows.values()))==len(rows)
    assert list(rows)==sorted(rows)
    return dict(worker_list_sha256=sha256(data).hexdigest(),local=rows)


def verify(saved):
    counts = Counter()
    index = sha256()
    size = 0
    seen = set()
    for source,name in sorted(saved["local"].items()):
        assert name not in seen
        seen.add(name)
        assert re.fullmatch(r"receipts/[a-zA-Z0-9_./-]+\.(json|gz|cache)",source)
        assert re.fullmatch(r"(selection|calibration|span|frontier)/[a-zA-Z0-9_./-]+\.(json|gz)",name)
        file = X/name
        assert file.resolve().is_relative_to(X) and not file.is_symlink()
        if source.endswith(".cache"):
            assert source in ("receipts/frontier/fused.cache","receipts/frontier/separate.cache")
            d = sha256(gzip.decompress(file.read_bytes())).hexdigest()
        else:
            assert Path(source).name==file.name
            d = digest(file)
        index.update(f"{d}  {source}\n".encode())
        counts[Path(name).parts[0]] += 1
        size += file.stat().st_size
    assert index.hexdigest()==saved["worker_list_sha256"]
    print(len(seen),"files",size,"bytes",dict(sorted(counts.items())))
    print("numerical receipt list",index.hexdigest())


if __name__=="__main__":
    assert __debug__
    ap = argparse.ArgumentParser()
    ap.add_argument("--new",type=Path,help="import the sorted list once after collection")
    a = ap.parse_args()
    dest = Path(__file__).with_name("inventory.json")
    if a.new:
        result = import_list(a.new)
        with dest.open("x") as f:
            json.dump(result,f,indent=2,sort_keys=True)
            f.write("\n")
    verify(json.loads(dest.read_bytes()))
