"""Score the routed contribution on the first panel, with the policy in mixture.md."""

import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path
from time import perf_counter_ns

import numpy as np
import torch
from torch.nn import functional as F

from bench import digest, encode, machine, pins
from heldout import pins as policy_pins
from mixture_fit import fit, residual
from routed import Weights, array_hash, capture
from seeded import mask
from tables import check, mixed, walsh

HERE = Path(__file__).resolve().parent
KINDS = ("bf16", "fp8")
NTOKENS = 5184
NEXPERTS = 256


def inputs(root, kind, calibrating):
    """Regenerate the same projections, chunking by expert exactly as in routed.py."""
    t0 = perf_counter_ns()
    receipts = [root / f"expert{i}.json" for i in range(0, 256, 32)]
    runs = [r for path in receipts for r in json.loads(path.read_text())["runs"]]
    if [r["expert"] for r in runs] != list(range(NEXPERTS)):
        raise ValueError("incomplete census")
    gate = Weights(root)
    hidden, ids, diff = capture(root / "capture", root)
    path = root / "capture/scores.npy"
    meta = json.loads((root / "capture/capture.json").read_text())
    if diff != 0 or digest(path) != meta["outputs"]["scores.npy"]["sha256"]:
        raise ValueError("router disagreement")
    sl = slice(0, 576) if calibrating else slice(576, None)
    x = np.empty((576 if calibrating else NTOKENS, 8, 512), dtype=np.float32)
    index, coef = ids[sl].numpy(), np.load(path, allow_pickle=False).reshape(-1, 8)[sl]
    w = np.empty((NEXPERTS, 2048, 512), dtype=np.float32)

    for e in range(NEXPERTS):
        ii, jj = np.nonzero(index == e)
        if len(np.unique(ii)) != len(ii):
            raise ArithmeticError("duplicate route")
        g, up, down = gate.pair(e)[KINDS.index(kind)]
        h = hidden[sl][ii]
        routed = (F.silu(F.linear(h, g)) * F.linear(h, up)).numpy()
        w[e] = down.numpy()
        x[ii, jj] = routed
        chk = np.concatenate((routed, w[e])) if calibrating else routed
        if array_hash(chk) != runs[e][kind]["bank" if calibrating else "later"]:
            raise ValueError(("changed projection", e))
    if not np.all((index >= 0) & (index < 256)) or not np.isfinite(x).all():
        raise ValueError("invalid routed inputs")
    files = ["routed.py", "mixture.md", "mixture_fit.py", "mixture.py", "fp8_weights.py", "seeded.py"]
    stamp = dict(
        kind=kind,
        machine=machine(),
        torch=torch.__version__,
        sources={**policy_pins(), **pins(), **{k: digest(HERE / k) for k in files}},
        capture=digest(root / "capture/capture.json"),
        census={p.name: digest(p) for p in receipts},
        weights=sha256(memoryview(w)).hexdigest(),
    )
    panel = dict(
        x=array_hash(x),
        index=array_hash(index),
        scores=array_hash(coef),
        setup_ns=perf_counter_ns() - t0,
    )
    return (x, w, index, coef), runs, stamp, panel


def projection(data, rows=None, rotation=None):
    """Original outputs or the residual from A4 (rows) or W4A4 (rotation)."""
    x, w, index, coef = data
    y = np.zeros((len(x), 2048), dtype=np.float64)
    local = []

    for e in range(NEXPERTS):
        i, j = np.nonzero(index == e)
        vals = np.zeros(3)
        if len(i):
            values = x[i, j].astype(float)
            down = w[e].astype(float)
            if rotation is not None:
                a, s = rotation
                transform = (a * s[e]).astype(float).T
                joint = np.concatenate((values, down))
                coded = encode((joint @ transform) / np.sqrt(512))
                result = coded[: len(i)] @ coded[len(i) :].T - values @ down.T
            elif rows is not None:
                result = rows[i, j] @ down.T
            else:
                result = values @ down.T
            y[i] += result * coef[i, j, None].astype(float)
            vals = np.bincount(i // 1728, weights=np.sum(result**2, axis=1), minlength=3)
        local.append(vals.tolist())
    return dict(tokens=np.sum(y**2, axis=1).tolist(), local=local)


def evaluate(data, runs, kind, fit):
    x = data[0]
    b = fit["bank"]
    labels = {"plain": "+" * 128, "dyadic": b["pilots"][2]["mask"]}
    for n in b["brackets"]:
        for run in b["trials"][str(n)]:
            if run["arm"] == "search":
                labels[f"{n}/{run['seed']}"] = run["mask"]
    ref = projection(data)
    if not min(ref["tokens"]) > 0:
        raise ValueError("zero reference")
    a4 = {}
    for bits in sorted(set(labels.values())):
        s = np.array([1 if k == "+" else -1 for k in bits], dtype=np.int64)
        v = np.empty(x.shape, dtype=float)
        for i in range(0, len(x), 288):
            v[i : i + 288] = residual(x[i : i + 288], s)
        a4[bits] = projection(data, rows=v)
        del v
    print("A4 masks scored", len(a4), flush=True)

    w4 = {}
    single = 1 - 2 * np.random.default_rng(104729).integers(2, size=512)
    for name, table in [("walsh", walsh(512)), ("mixed", mixed(512))]:
        plain = np.ones((256, 512), dtype=np.int8)
        selected = plain.copy()
        for e, r in enumerate(runs):
            s = r[kind]["tests"][name]["attempts"][-1]["mask"]
            if s is not None:
                selected[e] = mask(s)
        variants = {"plain": plain, "selected": selected, "single": np.broadcast_to(single, plain.shape)}
        w4[name] = dict(table=check(table), arms={})
        for arm, signs in variants.items():
            w4[name]["arms"][arm] = projection(data, rotation=(table, signs))
            print(name, arm, "W4A4 scored", flush=True)
    return dict(labels=labels, reference=ref, a4=a4, w4=w4)


@torch.inference_mode()
def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["fit", "test"])
    p.add_argument("root", type=Path)
    p.add_argument("kind", choices=KINDS)
    args = p.parse_args()
    root, kind = args.root, args.kind
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    fit_path = root / f"moe-{kind}.json"
    scores = root / f"moe-{kind}.jsonl.gz"
    calibrating = args.mode == "fit"
    if scores.exists() or (calibrating and fit_path.exists()):
        p.error("use fresh paths")
    if not calibrating and not all((root / f"moe-{k}.json").is_file() for k in KINDS):
        p.error("freeze both arms first")
    data, runs, stamp, prep = inputs(root, kind, calibrating)
    print("Prepared", kind, args.mode, prep["setup_ns"] / 1e9, flush=True)

    if calibrating:
        result = dict(**stamp, cal=prep, bank=fit(*data))
        path = fit_path
        out = path.open("x")
    else:
        frozen = json.loads(fit_path.read_text())
        if any(frozen[k] != v for k, v in stamp.items()):
            raise ValueError("fit stamp")
        result = dict(fit=digest(fit_path), eval=prep, **evaluate(data, runs, kind, frozen))
        path = scores
        out = gzip.open(path, "xt", compresslevel=6)
    with out as f:
        json.dump(result, f, sort_keys=True, allow_nan=False, separators=(",", ":"))
        f.write("\n")
    print(path, digest(path), flush=True)


if __name__ == "__main__":
    main()
