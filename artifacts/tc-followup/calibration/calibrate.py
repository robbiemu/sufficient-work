"""Matched time for packed dense and changed-coordinate paths on the recovered Qwen banks."""
from time import perf_counter
START = perf_counter()
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
import numpy as np

from night_guard import poll
from recover_qwen import check_weights, pins, BANKS, torch, nd
from capture_shared import PROJECTION, bank_id, as_float, raw_hash
from safetensors import safe_open
from int_products import Kernels
import centers as c
import lattice

FOLDER = Path("receipts/clipping")
ORDER = (0, 12, *(i for i in range(24) if i not in (0,12)))
TASKS = [(i, name) for i in ORDER for name in PROJECTION]
FILES = ("calibrate.py", "centers.py", "block_search.py", "lattice.py", "int_products.py",
         "tiles.cpp", "dyadic.py", "loss_sketch.py", "frontier.py", "recover_qwen.py",
         "capture_shared.py", "night_data.py", "night_guard.py", "one_cpu.sh", "qwen-pins.json")


def provenance(files):
    return {n: nd.digest(Path(__file__).with_name(n)) for n in files}


def encoded(z):
    return (json.dumps(z, separators=(",", ":"), sort_keys=True, allow_nan=False)+"\n").encode()


def log(**z):
    print(encoded(z).decode(), end="", flush=True)


def order(methods, idx, r):
    j = idx % len(methods)
    cycle = methods[j:]+methods[:j]
    return cycle if r == 0 else cycle[::-1]


def bench(w, x, kernel, methods, expected):
    t = perf_counter()
    _, (qw, _, _) = c.weights(w)
    _, (qx, _, _) = c.activations(x)
    values = {label: [] for label in methods}
    for j in range(9):
        poll()
        for label in order(methods, j, 0):
            t0 = perf_counter()
            z = kernel.run(qw, qx, label)
            values[label].append(perf_counter()-t0)
            assert sha256(z.astype("<i4", copy=False).tobytes()).hexdigest() == expected
            del z
    return dict(seconds=values, total=perf_counter()-t)


def load_layer(handle, banks, number):
    t = perf_counter()
    x, w = {}, {}
    for name, (path, idx, m, d) in PROJECTION.items():
        poll()
        bank = bank_id(number, idx)
        if bank not in x:
            raw = banks[bank]
            assert raw.shape == (64, d) and raw_hash(raw) == pins()["validation"][bank]
            x[bank] = as_float(raw)
        tensor = handle.get_tensor(f"model.layers.{number}.{path}.{name}.weight")
        assert tensor.dtype == torch.bfloat16 and tensor.shape == (m, d)
        w[name] = tensor.float().numpy()
    assert len(x) == 4 and len(w) == 7
    return w, x, perf_counter()-t


def measure_layer(handle, banks, kernel, number, plan):
    t = perf_counter()
    development = number in ORDER[:2]
    weights, activations, elapsed = load_layer(handle, banks, number)
    rows = {}
    methods = ["dense", "activation", "weight"] if development else ["dense", "guard"]
    old = pins()["sketches"]
    for r in range(2):
        cache = {m: {} for m in methods}
        for name, (path, idx, m, d) in PROJECTION.items():
            pos = TASKS.index((number,name))
            group = bank_id(number, idx)
            w, x = weights[name], activations[group]
            row = rows.setdefault(name, dict(pos=pos, shape=[m,d], bank=group, passes=[]))
            measurements = []
            for label in order(methods, pos, r):
                poll()
                result, cost, diag, table, (y,e) = c.measure(
                    w, x, kernel, label, group, cache[label], old[pos], plan)
                measurements.append(cost)
                start = perf_counter()
                if "check" in row:
                    assert row["check"] == result and row["census"] == diag and row["blocks"] == table
                else:
                    row.update(check=result, census=diag, blocks=table)
                cost["cross_check_s"] = perf_counter()-start
            row["passes"].append(measurements)
            if r == 1:
                poll()
                if development:
                    row["bench"] = bench(w, x, kernel, methods, result["product"])
                poll()
                start = perf_counter()
                row["lattice"] = lattice.acquire(y, e, w, x, pos)
                row["lattice_seconds"] = perf_counter()-start
            del y
        assert all(len(v)==4 for v in cache.values())
    return dict(number=number, rows=rows, read=elapsed, through=perf_counter()-t,
                peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("phase", choices=["development", "comparison"])
    ap.add_argument("begin", type=int, nargs="?", default=0)
    ap.add_argument("end", type=int, nargs="?", default=24)
    a = ap.parse_args()
    poll(force=True)
    code = provenance(FILES)
    build = json.loads(Path("receipts/kernel-build.json").read_bytes())
    assert code["tiles.cpp"] == build["source"]
    assert build["binary"] == nd.digest(Path("bins/tiles.so"))
    code["tiles.so"] = build["binary"]
    development = a.phase == "development"
    plan = None
    if not development:
        code.update(provenance(["clip-choice.json"]))
        plan = json.loads(Path(__file__).with_name("clip-choice.json").read_bytes())["thresholds"]
    kernel = Kernels()
    root = check_weights()
    capture = json.loads(Path("receipts/qwen-capture.json").read_bytes())
    assert nd.digest(BANKS) == capture["digest"] and pins()["validation"] == capture["banks"]
    code["inputs"] = capture["digest"]
    FOLDER.mkdir(exist_ok=True)
    with (np.load(BANKS, allow_pickle=False) as banks,
          safe_open(str(root/"model.safetensors"), framework="pt", device="cpu") as handle):
        start = perf_counter()-START
        log(code=code, setup=start)
        for number in (ORDER[:2] if development else ORDER[2:])[a.begin:a.end]:
            poll(force=True)
            path = FOLDER/f"layer-{number:02d}.json.gz"
            if path.exists():
                prev = json.loads(gzip.decompress(path.read_bytes()))
                assert prev["code"] == code and prev["number"] == number
                continue
            item = measure_layer(handle, banks, kernel, number, plan)
            item.update(code=code, plan=plan, setup=start)
            z = perf_counter()
            data = gzip.compress(encoded(item), compresslevel=4, mtime=0)
            tmp = path.with_suffix(".part")
            with tmp.open("wb") as f:
                f.write(data)
            tmp.rename(path)
            log(name=path.name, sha256=sha256(data).hexdigest(), elapsed=item["through"],
                peak=item["peak"], receipt_s=perf_counter()-z)


if __name__ == "__main__":
    assert __debug__ and torch.get_num_threads() == 1
    run()
