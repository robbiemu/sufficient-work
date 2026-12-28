"""One persistent expansion allowance per projection. Reruns cannot restart its meter."""
from time import perf_counter
START = perf_counter()
import argparse
from hashlib import sha256
import gzip
import json
from pathlib import Path
import resource

from night_guard import poll
import block_search as bs

SRC = Path("receipts/clipping")
DEST = Path("receipts/curves")


def wire(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()


def log(**z):
    print(wire(z).decode(), end="", flush=True)


def code():
    return {key: sha256(Path(__file__).with_name(key).read_bytes()).hexdigest()
            for key in ("search.py", "block_search.py", "frontier.py", "loss_sketch.py", "night_guard.py")}


def run(name, rec, fingerprint, pins):
    pos = rec["pos"]
    path = DEST / f"solve-{pos:03}.json.gz"
    reservation = DEST / f"reservation-{pos:03}.json"
    src = dict(code=pins, source=fingerprint, table=rec["check"]["table"],
               pos=pos, name=name, work=bs.LIMIT, slots=bs.STATES)
    if reservation.exists():
        assert reservation.read_bytes() == wire(src)
        if path.exists():
            assert json.loads(gzip.decompress(path.read_bytes()))["inputs"] == src
        else:
            log(stopped=pos, incomplete_reservation=True)
        return
    assert not path.exists()
    poll()
    rows = rec["blocks"]
    assert sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest() == src["table"]
    start = perf_counter()
    with reservation.open("xb") as f:
        f.write(wire(src))
    meter = bs.Meter()
    result = dict(inputs=src, outcome="ok", blind=None)
    try:
        value = bs.both(rows, meter)
        # Snapshot before any optional blind comparison changes the meter.
        value["trace"] = vars(meter).copy()
        result["curve"] = value
    except bs.Stop as error:
        result.update(outcome="cap", stop=error.args[0])
    result["search_s"] = perf_counter()-start
    if result["outcome"] == "ok" and (len(rows)==2 or (pos<14 and len(rows)==14)):
        t = perf_counter()
        try:
            blind = bs.blind(rows, meter, len(value["old"])+len(value["new"]))
            assert [(a,b) for a,b,_ in value["new"]] == [(a,b) for a,b,_ in blind]
            result["blind"] = dict(size=len(blind), tested=1 << len(rows))
        except bs.Stop as error:
            result["blind"] = dict(cap=error.args[0])
        result["blind_s"] = perf_counter()-t
    result["meter"] = vars(meter)
    result["peak"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    data = gzip.compress(wire(result), compresslevel=4, mtime=0)
    tmp = path.with_suffix(".part")
    with tmp.open("wb") as f:
        f.write(data)
    tmp.rename(path)
    log(name=path.name, sha256=sha256(data).hexdigest(), elapsed=perf_counter()-start,
        count=len(result.get("curve", {}).get("new", [])), work=meter.used, status=result["outcome"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("start", type=int, nargs="?", default=0)
    ap.add_argument("end", type=int, nargs="?", default=24)
    a = ap.parse_args()
    poll(force=True)
    pins = code()
    DEST.mkdir(exist_ok=True)
    order = [0, 12, *(i for i in range(24) if i not in (0, 12))]
    log(code=pins, setup=perf_counter()-START)
    for j in range(a.start, a.end):
        poll(force=True)
        src = SRC/f"layer-{order[j]:02}.json.gz"
        digest = sha256(src.read_bytes()).hexdigest()
        layer = json.loads(gzip.decompress(src.read_bytes()))
        assert layer["number"] == order[j]
        for pin in ("block_search.py", "loss_sketch.py", "frontier.py"):
            assert pins[pin] == layer["code"][pin]
        items = sorted(layer["rows"].items(), key=lambda r:r[1]["pos"])
        assert [v["pos"] for k, v in items] == list(range(7*j,7*j+7))
        for name, rec in items:
            run(name, rec, digest, pins)


if __name__ == "__main__":
    assert __debug__
    main()
