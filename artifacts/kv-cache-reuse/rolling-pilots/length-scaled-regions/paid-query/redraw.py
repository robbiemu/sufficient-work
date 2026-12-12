"""Fresh seeded short calls. Split uses the independent completed tape after issuance."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from short import query
from audit_paid import event_replay, population, realized
from calibrate import BANK, OFFSETS
from dyadic_index import Writer
from inputs import checksum, decode, digest, iv
from lifecycle import grow, trajectory
from replay_paid import phase_for
from split_control import SplitState, matched_split

CASES = ("pg19-16384", "ruler-16384", "nested")


def trial(w, q, case, t, draw, cold, mpfr, state, alias=None):
    seed = 4_000_000_000+CASES.index(case)*1_000_000+draw*100_000+w.n
    phase = phase_for(w.n-1, w.targets)
    if alias is None:
        r = query(w, q, phase, seed=seed)
    else:
        from packed import packed_query
        r = packed_query(w, alias, q, phase, seed=seed)
    log = r.log
    paid = log["traffic"]
    bits = r.tape.receipt()
    assert not bits["requires_dense"] and bits["gap_bits"] == 0
    assert len(r.proposed) == w.m-1 and not log["grid"]["terminal_enabled"]
    # The reader has finished and its original receipt is frozen.
    marks = np.asarray(r.tape.complete(w.m))
    kw, vw = w.k[:w.n], w.v[:w.n]
    ret, origins, lo, hi, values = population(q, kw, vw, w.m, mpfr)
    assert np.array_equal(origins, r.origins) and np.array_equal(ret, r.retained)
    first, hot, reached, _ = event_replay(r, marks, lo, hi, values)
    last = np.array([a[-1] for a in reached])
    match = matched_split(
        q, kw, r.m, marks, origins, last, publication_pools=[s["pool"] for s in w.seals],
        cold_visible=cold, threshold_lows=iv.down(last), threshold_highs=iv.up(last),
        mark_lows=np.maximum(0., iv.down(marks)), mark_highs=np.minimum(1., iv.up(marks)),
        expected_hits=first < 65535, expected_heavy=hot < 65535, reached_tau=reached,
        outward_grid=True, fallback=not log["issued"], state=state)
    sentinel = max(map(len, reached))
    assert np.array_equal(match.first_entry, np.minimum(first, sentinel))
    assert np.array_equal(match.first_heavy_entry, np.minimum(hot, sentinel))
    assert match.ledger["V_B"] == paid["V_B"] and r.tape.receipt() == bits == log["random"]
    errors = realized(lo, hi, values, r.output)
    assert max(log["rms_upper"]) <= .05
    if not log["issued"]:
        assert max(errors) <= .00541
    return dict(offset=t, visible=w.n, draw=draw, seed=seed, issued=int(log["issued"]),
                reason=log["dense_reason"], guard=max(log["rms_upper"]), error=max(errors),
                stops=r.stops, checks=len(r.events), joint=paid["joint_B"], bits=bits["random_bits"],
                priced=log["joint_plus_source_B"], split=match.ledger["joint_B"], tape=digest(marks),
                trace=sha256(json.dumps(log["attempts"],sort_keys=True).encode()).hexdigest(),
                output=log["output_sha256"])


def run(raw, mpfr, out, case, draw, start, end, packed=False):
    alias = None
    if packed:
        from packed import Alias
        alias = Alias()
    k, v, windows, _ = trajectory(raw, case)
    targets = tuple(int(ps[i]) for _, _, ps in windows for i in OFFSETS)
    assert checksum(BANK) == json.loads(BANK.with_name("calibration.json").read_bytes())["bank_sha256"]
    w = Writer(len(k), BANK.read_bytes(), targets)
    state = SplitState()
    _, qs, pos = windows[0]
    out.mkdir(parents=True, exist_ok=True)
    with (out/f"{case}-{draw}-{start}-{end}.jsonl").open("w") as f:
        for i in range(end):
            old = w.m
            grow(w, k, v, int(pos[i])+1)
            if alias is not None and w.m != old:
                alias.publish(w)
            if i < start:
                continue
            r = trial(w, decode(qs[i]), case, i, draw, int(pos[0])+1, mpfr, state, alias)
            print(json.dumps(r, sort_keys=True, allow_nan=False), file=f, flush=True)
            if i % 32 == 0 or i == end-1:
                print(case, draw, i, r["priced"], r["split"], flush=True)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for name in ("raw", "mpfr", "out"):
        p.add_argument(name, type=Path)
    p.add_argument("--case", required=True, choices=CASES)
    p.add_argument("--draw", required=True, type=int, choices=(1, 2))
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--end", type=int, default=384)
    p.add_argument("--packed", action="store_true")
    a = p.parse_args()
    assert 0 <= a.start < a.end <= 384
    run(a.raw, a.mpfr, a.out, a.case, a.draw, a.start, a.end, a.packed)
