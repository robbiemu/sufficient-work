"""Preserve the private scored inputs for a separate paid four-query check."""
import json
import shutil
from time import perf_counter

import night_current as current
from night_data import dump, digest

CAP = 80*(1<<30)
DRIVER = digest(__file__)


def retain(dest, record):
    """Only change the final-panel destination callback, after metric computation."""
    start = perf_counter()
    assert record["stage"]=="final" and "chunks" in record
    assert record["chunks"]["current"]==current.DRIVER
    key = record["chunks"]["key"]
    p = current.parts
    root = p.LIVE.pop(key)
    assert root == p.FOLDER/("chunks-"+key) and root.resolve()==root
    # Tapes are already on disk. Limit the portion kept beyond this panel.
    used = sum(x.stat().st_size for x in root.rglob("*") if x.is_file())
    prior = sorted(dest.parent.glob("final-*.json"))
    assert len(prior)==record["idx"]
    running = sum(json.loads(x.read_bytes())["retention"]["bytes"] for x in prior)
    allowed = running+used<=CAP and shutil.disk_usage(root).free>CAP
    record["retention"] = dict(source=DRIVER,kept=allowed,bytes=used if allowed else 0,
                               previous=running,limit=CAP,review_s=perf_counter()-start)
    dump(dest,record)
    if not allowed:
        shutil.rmtree(root)
    print("private_tape",record["idx"],record["retention"]["bytes"],flush=True)


if __name__=="__main__":
    current.parts.complete = retain
    current.main()
