"""Diagnose inconclusive suffix activation minors. No model calls or loss searches."""
from hashlib import sha256
import json
import math
from pathlib import Path
from time import perf_counter

import numpy as np

import shear_rank as sr


def primitive(row):
    if not any(row):
        return [0]*len(row)
    g = math.gcd(*row)
    if next(t for t in row if t) < 0:
        g = -g
    return [t//g for t in row]


def integral(row):
    assert np.isfinite(row).all() and row.dtype == np.float64
    parts = [float(x).as_integer_ratio() for x in row]
    scale = max(b for a, b in parts)
    # All denominators are powers of two.
    return primitive([a*(scale//b) for a, b in parts])


def reduce_row(row, basis):
    for i in sorted(basis):
        if row[i]:
            u = basis[i]
            row = primitive([u[i]*x-row[i]*y for x, y in zip(row, u, strict=True)])
            assert not row[i]
    return row


def rank_basis(suffix):
    basis, keep = {}, []
    rows = [integral(r) for r in suffix.T]
    for index, row in enumerate(rows):
        v = reduce_row(row, basis)
        if any(v):
            j = next(i for i, x in enumerate(v) if x)
            assert j not in basis
            basis[j] = v
            keep.append(index)
    # The echelon pivots are distinct. Each omitted row must be in the span.
    assert all(not any(reduce_row(row, basis)) for row in rows)
    h = sha256(json.dumps([basis[i] for i in sorted(basis)],
                          separators=(",", ":")).encode("ascii")).hexdigest()
    return dict(basis=keep, pivots=sorted(basis), rank=len(basis), echelon=h,
                nonzero_distinct=len(sr.cols(suffix)), columns=len(rows))


def diagnosis(a, b, delta, width, s, tick=lambda: None):
    start = perf_counter()
    suffix = b[-b.shape[1]-s:]
    frame = rank_basis(suffix)
    checked = perf_counter()
    # Keep original shape, right support length and all free-coordinate rules.
    reduced = np.zeros_like(b)
    keep = frame["basis"]
    reduced[:, keep] = b[:, keep]
    new = sr.test(a, reduced, delta, width, s, tick)
    if new["certified"]:
        assert new["frame"]["keep"] == keep
        assert new["frame"]["det"] != 0
    return dict(frame=frame, sparse=new, basis_s=checked-start,
                response_s=perf_counter()-checked)


def main():
    import os
    import resource
    import torch
    import measure_shear as ms
    from night_data import SCRIPTS, digest, dump, prepare
    from night_guard import poll
    from safetensors import safe_open

    start = perf_counter()
    folder = Path("receipt")
    dst = folder/"deficiency.json"
    assert not dst.exists()
    root, _, _, _, meta = prepare("data/panels.json", SCRIPTS/"draws.json")
    ms.ready(folder)
    src = Path("data/activations.npz")
    cap = json.loads((folder/"capture.json").read_bytes())
    assert digest(src) == cap["activation_sha256"] and cap["checkpoint"] == meta["checkpoint"]
    pins = {k:digest(SCRIPTS/k) for k in ms.SOURCE}
    assert pins["capture_shared.py"] == cap["capture_sha256"]
    entries = []
    checked, failures = {}, {}
    for phase in ("tile", "thin"):
        files = sorted(folder.glob(f"shear-{phase}-???.json"))
        checked[phase] = len(files)
        failures[phase] = []
        for file in files:
            rec = json.loads(file.read_bytes())
            assert rec["run"]["sources"] == pins and rec["phase"] == phase
            if not rec["sparse"]["certified"]:
                failures[phase].append(rec["pos"])
                fail = rec["sparse"]["failed"]
                if all(t == "activation minor" for p, t in fail) and fail:
                    entries.append((file, rec))
    assert checked["tile"] == 168 and failures["tile"] == [87]
    results = []
    with (np.load(src, allow_pickle=False) as banks,
          safe_open(str(root/"model.safetensors"), framework="pt",device="cpu") as handle):
        setup_s = perf_counter()-start
        for file, rec in entries:
            poll(force=True)
            begin = perf_counter()
            pos = rec["pos"]
            block, name = ms.TASKS[pos]
            path, group, m, k = ms.PROJECTION[name]
            ident = ms.bank_id(block, group)
            raw = banks[ident]
            tensor = f"model.layers.{block}.{path}.{name}.weight"
            assert rec["tensor"] == tensor and rec["bank"] == ident
            assert ms.raw_hash(raw) == cap["banks"][ident] and raw.shape == (64,k)
            b = ms.as_float(raw).astype(np.float64).T
            weight = handle.get_tensor(tensor)
            assert weight.dtype == torch.bfloat16 and tuple(weight.shape) == (m,k)
            a = weight.float().numpy().astype(np.float64)
            read = perf_counter()
            (u, v), ids = ms.candidates(a)
            encode = perf_counter()
            assert rec["table"] == ms.budget.receipts()[pos]["sha256"]
            old = ms.budget.load(pos)
            assert ms.agree(old,b,ids) == rec["codes_checked"]
            check = perf_counter()
            width = 64 if rec["phase"] == "tile" else 1
            s = 1 if width == 64 else sr.minimum(m,k,64)
            assert s == rec["sparse"]["s"] and width == rec["sparse"]["width"]
            result = diagnosis(a,b,v-u,width,s,poll)
            results.append(dict(pos=pos, source=file.name, parent=digest(file),
                                read_s=read-begin, encode_s=encode-read, check_s=check-encode,
                                all_s=perf_counter()-begin, **result))
    out = dict(run=meta, sources=pins, code=digest(__file__), checked=checked, failures=failures,
               peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               activation=cap["activation_sha256"],setup_s=setup_s, results=results,
               wall_s=perf_counter()-start)
    tmp = dst.with_suffix(".partial")
    dump(tmp, out)
    assert json.loads(tmp.read_bytes()) == out
    os.link(tmp, dst)
    tmp.unlink()
    print(dst.name, checked, failures, len(results), digest(dst), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
