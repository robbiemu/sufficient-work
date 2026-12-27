"""External reviewer and acquisition of the previous minimum, never the timed solver."""
from time import perf_counter_ns as now
START = now()
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import resource

from night_guard import poll
if __name__ == "__main__":
    poll(force=True)
from cohort import HERE, PAIRS
from sources import MODELS, Census, info
import decisions as d
import reference


def encode(obj):
    return (json.dumps(obj, separators=(",", ":"), sort_keys=True, allow_nan=False)+"\n").encode()


def pin(obj):
    return sha256(encode(obj)).hexdigest()


def read(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw)), sha256(raw).hexdigest()


def write(path, obj):
    assert not path.exists()
    tmp = path.with_suffix(".new")
    assert not tmp.is_symlink()
    with tmp.open("wb") as f:
        f.write(gzip.compress(encode(obj), compresslevel=3, mtime=0))
    # No numerical partial may be mistaken for a complete layer.
    assert not path.exists()
    tmp.rename(path)


def hashes(files):
    return {f: sha256((HERE/f).read_bytes()).hexdigest() for f in files}


def path_for(model, split, i):
    return Path(f"receipts/oracle-{model}-{split}/layer-{i:02}.json.gz")


def layers(model, phase):
    return [i for i in range(MODELS[model][0])
            if info(model, i)[1] == (phase == "dev")]


def exact(census, i, source):
    start = now()
    xs, input_ns = census.inputs(i)
    maps = {}
    for name, (_, group, m, k) in census.layout.items():
        poll()
        w, load = census.weight(i, name)
        t0 = now()
        table = reference.evaluate(w, xs[group], poll)
        t1 = now()
        limit = None
        try:
            curve = d.checked(d.exact_curve(table, poll), table)
        except d.frontier.ResourceLimit as err:
            curve, limit = None, err.args[0]
        t2 = now()
        floor = sum(min(a[1], b[1]) for a,b in table)
        assert curve is None or curve[0][0] == floor
        packet = d.loss_sketch.pack(m, k, *d.loss_sketch.grouped_coefficients(table, 1))
        code = sha256(packet).hexdigest()
        if census.model == "qwen" and census.split == "prior":
            pins = json.loads((HERE/"qwen-pins.json").read_bytes())["sketches"]
            assert code == pins[info("qwen",i)[0]+len(maps)]
        maps[name] = dict(load=load, table=table, curve=curve, cap=limit, floor=floor, packet=code,
                          packet_bytes=len(packet), form_ns=t1-t0, solve_ns=t2-t1, checks_ns=now()-t2)
        del table, w
    return dict(layer=i, capture=census.record, model=census.model, cohort=census.split,
                maps=maps, input_ns=input_ns, source=source, total_ns=now()-start,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def reference_source():
    return hashes(["oracle.py","sources.py","cohort.py","decisions.py","reference.py",
                     "dyadic.py","loss_sketch.py","frontier.py","qwen-pins.json",
                     "night_guard.py","plan.md","controls.md","larger.md","memory.md","one_cpu16.sh"])


def validate_reference(row, data, i):
    assert row["model"] == data.model and row["cohort"] == data.split and row["layer"] == i
    assert row["capture"] == data.record and row["source"] == reference_source()
    assert set(row["maps"]) == set(data.layout)
    for name, saved in row["maps"].items():
        assert len(saved["table"]) == data.layout[name][2]//64
        assert saved["floor"] == sum(min(x[1], y[1]) for x,y in saved["table"])
        if saved["cap"] is None:
            assert saved["floor"] == saved["curve"][0][0]
        else:
            assert saved["curve"] is None


def main(args):
    source = reference_source()
    data = Census(args.model, args.split, poll)
    for i in layers(args.model,args.phase):
        path = path_for(args.model,args.split,i)
        path.parent.mkdir(exist_ok=True)
        if path.exists():
            old, _ = read(path)
            validate_reference(old, data, i)
            continue
        poll(force=True)
        row = exact(data,i,source)
        validate_reference(row, data, i)
        poll(force=True)
        t0 = now()
        write(path,row)
        print("verified", args.model, args.split, i, len(row["maps"]),
              row["total_ns"], now()-t0, (now()-START)/1e9, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=MODELS)
    p.add_argument("split", choices=PAIRS)
    p.add_argument("phase", choices=("dev","hold"))
    main(p.parse_args())
