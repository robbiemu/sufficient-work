"""Preselected matched observations between the last two original training states."""
from time import perf_counter
START = perf_counter()
import argparse
from hashlib import sha256
import gzip
import json
from pathlib import Path

from night_guard import poll
import get_steps
import trajectory as tr
import features as ft
import collect as c
import policy as p


def pins():
    data = Path(__file__).with_name("late.json").read_bytes()
    assert sha256(data).hexdigest() == "1fc0c59e52622392ca378d9b9f0356e2299d4a263c9a425dafd855e556b468b5"
    return json.loads(data)


def run():
    poll(force=True)
    ap = argparse.ArgumentParser()
    ap.add_argument("action", choices=("fetch", "run"))
    ap.add_argument("start", type=int, nargs="?", default=0)
    ap.add_argument("end", type=int, nargs="?", default=6)
    z = ap.parse_args()
    get_steps.pins = tr.pins = pins
    if z.action == "fetch":
        get_steps.main()
        return
    files = ("late.py", "late.json", "get_steps.py", "trajectory.py", "features.py", "collect.py",
             "policy.py", "attention.py", "evaluate.py", "prepare.py", "draws.json")
    code = {n: sha256(Path(__file__).with_name(n).read_bytes()).hexdigest() for n in files}
    folder = Path("receipts/late")
    folder.mkdir(exist_ok=True)
    model = ft.checkpoint()
    c.log(setup=perf_counter()-START, code=code)
    for name in list(pins())[z.start:z.end]:
        poll(force=True)
        detail = tr.substitute(model, name)
        c.log(name=name, setup=detail["elapsed"])
        for key, loss in p.tasks(3)[16:]:
            file = folder/f"{name}-{key}-{loss}.json.gz"
            if file.exists():
                rec = json.loads(gzip.decompress(file.read_bytes()))
                assert rec["code"] == code and rec["checkpoint"]["pin"] == pins()[name]
                assert rec["key"] == key and rec["loss"] == loss
                continue
            t = perf_counter()
            rec = c.acquire(model, key, loss, None, "primary")
            assert rec["audit"] is None
            rec.update(code=code, checkpoint=detail)
            raw = json.dumps(rec, sort_keys=True, separators=(",", ":"), allow_nan=False)
            data = gzip.compress((raw+"\n").encode(), compresslevel=5, mtime=0)
            tmp = file.with_suffix(".part")
            with tmp.open("wb") as f:
                f.write(data)
            tmp.rename(file)
            c.log(name=file.name, sha256=sha256(data).hexdigest(), total_s=perf_counter()-t,
                  peak=rec["peak_kib"])


if __name__ == "__main__":
    assert __debug__
    run()
