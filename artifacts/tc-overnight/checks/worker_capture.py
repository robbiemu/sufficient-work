"""One-off metadata export on the worker after all jobs. Never copies arrays."""
from datetime import datetime,timezone
import fcntl
from hashlib import sha256
import json
from pathlib import Path
import re


ALLOWED = {"utc","available_kib","load1","gpu_pct","full_avg10","pass",
           "deadline","compute_count","error"}
SOURCE = Path("scripts/worker_capture.py")
FOLDER = Path("receipt")


def item(p):
    assert p.is_file() and not p.is_symlink()
    h = sha256()
    with p.open("rb") as f:
        for part in iter(lambda:f.read(65536),b""):
            h.update(part)
    return dict(sha256=h.hexdigest(),bytes=p.stat().st_size,modified=p.stat().st_mtime_ns)


def main():
    assert Path.cwd().name.startswith("sw-overnight.") and Path.cwd().parent==Path("/tmp")
    with Path("worker.lock").open("r") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        paths = sorted(FOLDER.iterdir())
        assert all(re.fullmatch(r"[A-Za-z0-9_.-]+",p.name) for p in paths)
        assert all(p.is_file() and not p.is_symlink() for p in paths)
        traces = {}
        files = {}
        dest = FOLDER/"worker.json"
        assert not dest.exists()
        for p in paths:
            files[p.name] = item(p)
            if p.suffix==".log":
                assert p.with_suffix(".out").is_file()
                entries = []
                for line in p.read_text(errors="ignore").splitlines():
                    if not line.startswith("guard "):
                        continue
                    parsed = json.loads(line[6:])
                    record = {k:v for k,v in parsed.items() if k in ALLOWED}
                    record["named_services"] = len(parsed.get("services",[]))
                    entries.append(record)
                assert entries
                traces[p.stem] = entries
        scripts = {q.name:item(q) for q in sorted(Path("scripts").iterdir()) if q.is_file()
                   and not q.is_symlink() and q.suffix in (".py",".sh",".json")}
        obj = dict(created=datetime.now(timezone.utc).isoformat(),files=files,
                   jobs=traces,scripts=scripts,source=item(SOURCE)["sha256"])
        with dest.open("x") as f:
            print(json.dumps(obj,separators=(",",":"),sort_keys=True),file=f)
        print(len(files),len(traces),item(dest))


if __name__=="__main__":
    main()
