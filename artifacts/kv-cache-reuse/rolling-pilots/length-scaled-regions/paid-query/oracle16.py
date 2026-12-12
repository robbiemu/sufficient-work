"""Full-information 16K controls. No reader may use the information granted here."""
from argparse import ArgumentParser
from pathlib import Path
import json
import sys

PARENT = Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic").resolve()
if (PARENT/"issue.py").exists():
    sys.path.insert(0, str(PARENT))

import numpy as np

from aggregate import EVIDENCE, stream
from audit_paid import audit, population, event_replay
from bounds import Access, Bounds
from calibrate import BANK, OFFSETS
from dyadic_index import Writer
from inputs import checksum, decode, digest, iv
from issue import Run
from lifecycle import trajectory, grow
from replay_paid import phase_for, seed_for


def compare(r, w, base, mpfr):
    log = r.log
    m = w.m
    assert w.width == 4 and not log["grid"]["terminal_enabled"]
    assert log["output_sha256"] == base["output_sha256"] and log["issued"] == base["issued"]
    assert log["traffic"]["joint_B"] == base["joint_B"] and log["random"]["random_bits"] == base["random_bits"]
    assert "/".join(str(t) if t is not None else "-" for t in r.stops) == base["levels"]
    marks = np.asarray(r.tape.complete(m))
    assert digest(marks) == base["mark_sha256"]
    ret, origins, lo, hi, vals = population(r.q, w.k[:w.n], w.v[:w.n], m, mpfr)
    assert np.array_equal(origins, r.origins) and np.array_equal(ret, r.retained)
    first, heavy, _, _ = event_replay(r, marks, lo, hi, vals)
    ids = np.arange(1, m)
    box = Bounds(Access(w), r.q, origins, log["phase"])
    code, _, c1 = box.refine(ids, 0)
    _, l2, c2 = box.refine(ids, 1, code)
    assert (lo[:, ids] >= l2).all() and (hi[:, ids] <= c2).all()
    assert (hi[:, ids] <= c1).all() and (hi[:, ids] <= box.hi[:, ids//4]).all()
    lower, upper = lo[:, :m].copy(), hi[:, :m].copy()
    lower[:, 0] = upper[:, 0] = 0.
    a = lower.reshape(4, -1, 4).max(axis=2)[:, ids//4]
    b = upper.reshape(4, -1, 4).max(axis=2)[:, ids//4]
    # Each column tracks a different proposal grant. Original, exact maximum,
    # unit envelope, and rowwise exact scores. Column four is an idealization.
    prop, second, raw, amb = np.zeros((4, 4, m), bool)
    for j, (active, rates, bought) in enumerate(r.bands):
        small = r.tlo[active, j, None]
        big = r.thi[active, j, None]
        low = iv.down(small*np.maximum(0., iv.down(marks[ids])))
        high = iv.up(big*np.minimum(1., iv.up(marks[ids])))
        exact = (a[active] >= high).any(axis=0)
        assert np.array_equal(exact, (b[active] >= low).any(axis=0))
        hits = (first[active, 1:] <= j).any(axis=0)
        prop[0, bought] = True
        prop[1, 1:] |= exact
        prop[2, 1:] = True
        prop[3, 1:] |= hits
        assert (prop[1] <= prop[0]).all() and (prop[3] <= prop[1]).all()
        s1 = c1[active] >= low
        s2 = c2[active] >= low
        second[:, 1:] |= prop[:, 1:] & s1.any(axis=0)
        raw[:, 1:] |= prop[:, 1:] & s1.any(axis=0) & s2.any(axis=0)
        # Lightweight trial only. A new rule may skip a raw K iff all heads
        # are proved misses or proved light hits. Revisit at every level.
        light = (l2[active] >= high) & (c2[active] < small)
        need = (s1 & s2 & ~light).any(axis=0)
        amb[:, 1:] |= prop[:, 1:] & need
        assert (hits <= raw[1, 1:]).all()
    assert np.array_equal(np.flatnonzero(prop[0]), r.proposed)
    assert set(np.flatnonzero(second[0])) == r.access.prefix_rows[1]
    if log["issued"]:
        assert set(ret) | set(np.flatnonzero(raw[0])) == set(r.access.key_rows)
        assert (np.any(heavy[:, 1:] != 65535, axis=0) <= amb[2, 1:]).all()
    rows = {}
    for i, name in enumerate(("frozen", "oracle", "unit", "ideal")):
        p1, p2 = (128*int(mask[i].reshape(-1, 4).any(axis=1).sum()) for mask in (prop, second))
        rk, rk2 = (256*(len(ret)+int(mask[i].sum()) if log["issued"] else w.n) for mask in (raw, amb))
        joint = base["coarse_B"]+p1+p2+rk+base["V_B"]
        rows[name] = [int(prop[i].sum()), p1, p2, rk, joint, joint-rk+rk2]
    assert rows["frozen"][:5] == [base[k] for k in ("proposals","prefix_1_B","prefix_2_B","raw_K_B","joint_B")]
    return dict(offset=base["offset"], issued=base["issued"], split=base["split_joint_B"],
                tape=base["mark_sha256"], output=base["output_sha256"], cases=rows)


def run(raw, case, mpfr, out, start, end):
    k, v, windows, source = trajectory(raw, case)
    _, qs, pos = windows[0]
    assert int(pos[0]) == 15936
    targets = tuple(int(ps[i]) for _, _, ps in windows for i in OFFSETS)
    w = Writer(len(k), BANK.read_bytes(), targets)
    size = 1152 if case == "nested" else 384
    base = [json.loads(x) for x in stream(EVIDENCE/"walk", f"{case}-0-{size}").splitlines()]
    assert checksum(BANK) == json.loads(BANK.with_name("calibration.json").read_bytes())["bank_sha256"]
    out.mkdir(parents=True, exist_ok=True)
    with (out/f"{case}-{start}-{end}.jsonl").open("w") as f:
        for t in range(end):
            n = int(pos[t])+1
            grow(w, k, v, n)
            if t < start:
                continue
            r = Run(w, decode(qs[t]), phase_for(n-1, targets), seed_for(n))
            row = compare(r, w, base[t], mpfr)
            print(json.dumps(row, sort_keys=True), file=f, flush=True)
            if t % 32 == 0 or t == end-1:
                print(case, t, row["cases"], row["split"], flush=True)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for name in ("raw", "mpfr", "out"):
        p.add_argument(name, type=Path)
    p.add_argument("--case", required=True, choices=("pg19-16384","ruler-16384","nested"))
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--end", type=int, default=384)
    a = p.parse_args()
    assert 0 <= a.start < a.end <= 384
    run(a.raw, a.case, a.mpfr, a.out, a.start, a.end)
