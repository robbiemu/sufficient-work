"""Development-only comparison of evaluation on two allowed CPU groups."""
from pathlib import Path
import json
import os
from time import perf_counter

from night_data import prepare, load_model, digest, encode, dump, SCRIPTS
from night_guard import poll
from night_panel import query, batches, source


def main():
    path = Path("receipt/development-01.json")
    old = json.loads(path.read_bytes())
    root, data, draws, code, meta = prepare("data/panels.json", SCRIPTS/"draws.json")
    model = load_model(root, meta)
    assert draws["development"][1] == old["subject"]
    rows = data["panels"][old["subject"]]
    enc = encode(rows[:1]+rows[4:8],code,meta["label_ids"])
    meta.update(source=source(),driver=digest(__file__),reference=digest(path))
    trials = []
    allowed = os.sched_getaffinity(0)
    try:
        for cpu in [17,12]:
            assert cpu in allowed
            poll(force=True)
            os.sched_setaffinity(0,{cpu})
            assert os.sched_getaffinity(0)=={cpu}
            start = perf_counter()
            q,norm,tq = query(model,enc,False)
            entries,blocks = batches(model,enc,q,norm,range(4),False)
            elapsed = perf_counter()-start
            nums = list(entries.values())
            before = old["head"]
            row = dict(cpu=cpu,norm2=norm.item(),query=tq,blocks=blocks,wall_s=elapsed,rows=nums,
                       same_query=norm.item()==before["query"]["norm2"],same_rows=nums==before["rows"][:4],
                       max_abs=max(abs(nums[i][-1]-before["rows"][i][-1]) for i in range(4)))
            trials.append(row)
            print(cpu,row["same_query"],row["same_rows"],row["max_abs"],flush=True)
    finally:
        os.sched_setaffinity(0,allowed)
    dump(Path("receipt/cpu-control.json"),dict(trials=trials,meta=meta))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
