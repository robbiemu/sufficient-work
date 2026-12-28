"""Export only metadata added after the first snapshot. Verify the older files."""
import fcntl
import json
from datetime import datetime,timezone
from pathlib import Path
import re

from worker_capture import item, ALLOWED, FOLDER


def main():
    assert Path.cwd().name.startswith("sw-overnight.") and Path.cwd().parent==Path("/tmp")
    with Path("worker.lock").open("r") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        previous = FOLDER/"worker.json"
        earlier = item(previous)["sha256"]
        assert earlier=="83e0205f52129dd029fd7d1ca1dfd931b880214804933fb7bea6ac0ab3722514"
        old = json.loads(previous.read_bytes())
        for name,meta in old["files"].items():
            assert meta==item(FOLDER/name)
        for name,meta in old["scripts"].items():
            assert meta==item(Path("scripts")/name)
        files = {}
        jobs = {}
        for p in sorted(FOLDER.iterdir()):
            if p.name in old["files"] or p==previous:
                continue
            assert re.fullmatch(r"(?:fused|stack|point)[a-z0-9.-]*",p.name)
            files[p.name] = item(p)
            if p.suffix==".log":
                entries = []
                for line in p.read_text(errors="ignore").splitlines():
                    if line.startswith("guard "):
                        r = json.loads(line[6:])
                        e = {k:v for k,v in r.items() if k in ALLOWED}
                        e["named_services"] = len(r.get("services",[]))
                        entries.append(e)
                assert entries and p.with_suffix(".out").is_file()
                jobs[p.stem] = entries
        scripts = {q.name:item(q) for q in sorted(Path("scripts").iterdir())
                   if q.name not in old["scripts"] and q.suffix==".py" and q.is_file()}
        obj = dict(snapshot=earlier,created=datetime.now(timezone.utc).isoformat(),
                   jobs=jobs,files=files,scripts=scripts)
        dest = FOLDER/"worker-close.json"
        with dest.open("x") as f:
            print(json.dumps(obj,separators=(",",":"),sort_keys=True),file=f)
        print(len(files),len(jobs),item(dest))


if __name__=="__main__":
    main()
