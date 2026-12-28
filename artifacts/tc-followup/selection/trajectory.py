"""Change only GPT-NeoX parameter states on an already frozen input panel bank."""
from time import perf_counter
START = perf_counter()

from hashlib import sha256
import argparse
from pathlib import Path
import gzip
import json

from night_guard import poll
from get_steps import pins, verify_file
import features as ft
from features import torch
from safetensors.torch import load_file
import policy as p
import collect
from attention import compare, energy


FOLDER = Path("receipts/trajectory")


def keyed(t):
    return "lm_head.weight" if t == "embed_out.weight" else t


def substitute(model, name):
    start = perf_counter()
    state = load_file(str(verify_file(name)), device="cpu")
    ready = {keyed(k): v for k, v in state.items()}
    assert len(ready) == len(state)
    base = model.state_dict()
    extra = set(ready)-set(base)
    missing = set(base)-set(ready)
    if extra or missing:
        print("check_keys", len(extra), sorted(extra)[:3], len(missing), sorted(missing)[:3])
        raise RuntimeError("unexpected tensor key set")
    assert all(ready[k].shape == x.shape and torch.isfinite(ready[k]).all() for k, x in base.items())
    differences = {}
    if name == "step143000":
        primary = ft.checkpoint()
        for k, w in primary.state_dict().items():
            poll()
            v = ready[k].float()
            if not torch.equal(v, w):
                differences[k] = dict(count=int((v != w).sum()), maximum=float((v-w).abs().max()))
        del primary
    else:
        differences = None
    result = model.load_state_dict(ready, strict=True)
    assert not result.missing_keys and not result.unexpected_keys
    assert all(torch.equal(w, ready[k].float()) for k, w in model.state_dict().items())
    return dict(name=name, pin=pins()[name], diffs_from_primary=differences,
                dtypes=sorted(set(str(t.dtype) for t in ready.values())),
                elapsed=perf_counter()-start, params=sum(t.numel() for t in ready.values()))


def main():
    poll(force=True)
    a = argparse.ArgumentParser()
    a.add_argument("action", choices=["validate", "collect"])
    a.add_argument("start", type=int, nargs="?", default=0)
    a.add_argument("end", type=int, nargs="?", default=5)
    arg = a.parse_args()
    FOLDER.mkdir(exist_ok=True)
    files = ("trajectory.py", "features.py", "prepare.py", "get_steps.py", "collect.py",
             "pythia.json", "draws.json", "attention.py", "policy.py")
    code = {n: sha256(Path(__file__).with_name(n).read_bytes()).hexdigest() for n in files}
    draws = json.loads(Path(__file__).with_name("draws.json").read_bytes())
    assert code["draws.json"] == "e7e48c887275b1b4942a44acf6c8cabff13e7ce251a4027a7a32706c26340747"
    model = ft.checkpoint()
    collect.log(initialization_s=perf_counter()-START, code=code)
    for name in list(pins())[arg.start:arg.end]:
        poll(force=True)
        detail = substitute(model, name)
        collect.log(model=name, count=detail["params"], dtypes=detail["dtypes"],
                    elapsed=detail["elapsed"], differences=len(detail["diffs_from_primary"] or {}))
        if arg.action == "validate":
            continue
        for key, loss in p.tasks(4)[16:]:
            dest = FOLDER/f"{name}-{key}-{loss}.json.gz"
            if dest.exists():
                rec = json.loads(gzip.decompress(dest.read_bytes()))
                assert rec["code"] == code and rec["checkpoint"]["pin"] == pins()[name]
                assert rec["key"] == key and rec["loss"] == loss
                continue
            started = perf_counter()
            rec = collect.acquire(model, key, loss, None, "primary")
            assert rec["audit"] is None
            rec.update(code=code, checkpoint=detail)
            packed = json.dumps(rec, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
            data = gzip.compress(packed+b"\n", compresslevel=5, mtime=0)
            tmp = dest.with_suffix(".part")
            with tmp.open("wb") as f:
                f.write(data)
            tmp.rename(dest)
            collect.log(model=name, panel=key, loss=loss, sha256=sha256(data).hexdigest(),
                        total_s=perf_counter()-started, peak=rec["peak_kib"])
        summaries = {}
        for key, loss in p.tasks(4)[16:]:
            poll()
            rec, g = p.read(FOLDER/f"{name}-{key}-{loss}.json.gz")
            for q in p.QUERIES:
                tag = key+"-"+loss+"-"+q
                z = compare(g, q, draws[tag])
                summaries[tag] = dict(energy=energy(g), full_order=p.order(p.score(g.sum(0), q)),
                                      head=z["head"], attention45=z["attention45"])
        totals = {}
        for loss in p.LOSSES:
            for q in p.QUERIES:
                for method in ("head", "attention45"):
                    subtotal = p.summary([v[method] for k, v in summaries.items()
                                          if k.endswith(loss+"-"+q)])
                    totals["-".join((method, loss, q))] = subtotal
        raw = (json.dumps(dict(rows=summaries, totals=totals), sort_keys=True, allow_nan=False,
                          separators=(",", ":"))+"\n").encode()
        dest = FOLDER/f"{name}.json"
        if dest.exists():
            assert dest.read_bytes() == raw
        else:
            with dest.open("xb") as f:
                f.write(raw)
        collect.log(model=name, summary=sha256(raw).hexdigest())


if __name__ == "__main__":
    assert __debug__
    main()
