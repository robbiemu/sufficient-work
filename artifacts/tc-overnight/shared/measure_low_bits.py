"""Transfer costs on the registered W4 candidates. No frontier search or model forward."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import sys
from time import perf_counter

import numpy as np
import torch
from safetensors import safe_open

import budget
import dyadic
import low_bits as lb
import measure_shear as ms
from night_data import SCRIPTS, digest, dump, prepare
from night_guard import poll


SOURCE = (*ms.SOURCE, "measure_low_bits.py", "low_bits.py")


def test_transfer(z, u, tab, reference):
    start = perf_counter()
    pkt = lb.encoder(z, u, tab, reference)
    coded = perf_counter()
    x, v = lb.decoder(pkt, z.shape, tab, reference)
    decoded = perf_counter()
    assert np.array_equal(x, z) and np.array_equal(v, u)
    fingerprint = dyadic.code_id(x, v)
    wire = hashlib.sha256(pkt).hexdigest()
    return dict(bytes=len(pkt), mode=-1 if reference else pkt[0], words=fingerprint, wire=wire,
                pack_s=coded-start, unpack_s=decoded-coded, verify_s=perf_counter()-decoded)


def run(handle, banks, cap, mids, pos, folder, pins, tab):
    poll()
    start = perf_counter()
    block, name = ms.TASKS[pos]
    path, group, m, d = ms.PROJECTION[name]
    ident = ms.bank_id(block, group)
    raw = banks[ident]
    assert ms.raw_hash(raw) == cap["banks"][ident] and raw.shape == (64, d)
    b = ms.as_float(raw).astype(np.float64).T
    tensor = f"model.layers.{block}.{path}.{name}.weight"
    weight = handle.get_tensor(tensor)
    assert weight.dtype == torch.bfloat16 and tuple(weight.shape) == (m,d)
    a = weight.float().numpy().astype(np.float64)
    assert np.isfinite(a).all() and m % 64 == 0 and d % 16 == 0
    got = perf_counter()
    codes = [dyadic.quantize(a, 7, div)[:2] for div in (7, 8)]
    built = perf_counter()
    profiles = []
    for z, u in codes:
        stats, hits = lb.profile(z, tab)
        profiles.append(dict(tags=stats.tolist(), exceptions=hits.tolist()))
    profiled = perf_counter()
    poll()
    old = budget.load(pos)
    assert old["tensor"] == tensor and old["bank"] == ident
    assert old["run"]["source"] == {k:pins[k] for k in ms.SOURCES}
    checks = ms.agree(old, b, codes)
    masks = {ph:ms.get_mask(ph, old, folder, mids) for ph in ("tile", "row")}
    checked = perf_counter()
    trials = {}
    for seq, kind in enumerate(("uniform7", "uniform8", "tile", "row")):
        poll()
        t0 = perf_counter()
        if seq < 2:
            z, u = codes[seq]
        else:
            repeat = 64 if kind == "tile" else 1
            choice = np.array([bool((masks[kind] >> (i // repeat)) & 1) for i in range(m)])
            z = np.where(choice[:, None], codes[1][0], codes[0][0])
            u = np.where(choice, codes[1][1], codes[0][1])
        assemble = perf_counter()-t0
        # Alternate comparator order by projection and encoding, with no warmups.
        ref_first = (pos+seq) % 2 == 0
        trials[kind] = dict(assemble_s=assemble, reference_first=ref_first)
        for ref in (ref_first, not ref_first):
            trials[kind]["raw" if ref else "charged"] = test_transfer(z, u, tab, ref)
        assert trials[kind]["raw"]["words"] == trials[kind]["charged"]["words"]
    return dict(pos=pos, tensor=tensor, layer=block, name=name, bank=ident,
                table=budget.receipts()[pos]["sha256"], codes_checked=checks,
                read_s=got-start, encode_s=built-got, profile_s=profiled-built,
                check_s=checked-profiled, transfer_s=perf_counter()-checked, trials=trials,
                profiles=profiles, masks={p:hex(v) for p,v in masks.items()},
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--first", type=int, required=True)
    parser.add_argument("--count", type=int, required=True)
    args = parser.parse_args()
    end = args.first+args.count
    assert 0 <= args.first < end <= 168
    start = perf_counter()
    root, _, _, _, meta = prepare("data/panels.json", SCRIPTS/"draws.json")
    folder = Path("receipt")
    mids = ms.ready(folder)
    src = Path("data/activations.npz")
    cap = json.loads((folder/"capture.json").read_bytes())
    assert digest(src) == cap["activation_sha256"] and cap["checkpoint"] == meta["checkpoint"]
    pins = {k:digest(SCRIPTS/k) for k in SOURCE}
    assert cap["capture_sha256"] == pins["capture_shared.py"]
    t0 = perf_counter()
    tab = lb.tables()
    meta.update(table_s=perf_counter()-t0, sources=pins, capture=ms.PINS["capture.json"],
                tree_log=ms.TREE_HASH, python=sys.version.split()[0], numpy=np.__version__,
                activation=cap["activation_sha256"], first=args.first, through=end,
                table_bytes=sum(x.nbytes for x in (tab.tag, tab.index, *tab.masks)))
    with (np.load(src, allow_pickle=False) as banks,
          safe_open(str(root/"model.safetensors"), framework="pt", device="cpu") as handle):
        meta["setup_s"] = perf_counter()-start
        for pos in range(args.first, end):
            dest = folder/f"lowbits-{pos:03d}.json"
            if dest.exists():
                raise FileExistsError(str(dest))
            tick = perf_counter()
            result = run(handle, banks, cap, mids, pos, folder, pins, tab)
            poll()
            result.update(run=meta, wall_s=perf_counter()-tick)
            tmp = dest.with_suffix(f".{os.getpid()}.partial")
            dump(tmp, result)
            assert json.loads(tmp.read_bytes()) == result
            os.link(tmp, dest)
            tmp.unlink()
            print(dest.name, round(perf_counter()-tick, 4),
                  result["peak_kib"], digest(dest), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    main()
