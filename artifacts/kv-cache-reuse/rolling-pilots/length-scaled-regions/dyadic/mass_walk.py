"""Separate, post-issuance K3 measurement with a full MPFR population check."""
from argparse import ArgumentParser
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from audit_paid import population
from calibrate import BANK, OFFSETS
from dyadic_index import Writer
from inputs import checksum, decode, digest, save
from issue import Run, sum_exact, rounded_up
from lifecycle import trajectory, grow
from ordinary import certify
from replay_paid import phase_for, seed_for


def check_mass(run, writer, mpfr, note):
    # This control has a different capability from the optional refinement.
    n = run.n
    absent = np.ones(n, bool)
    absent[run.access.key_rows] = False
    _, origin, lo, hi, _ = population(run.q, writer.k[:n], writer.v[:n], run.m, mpfr)
    if run.log["issued"]:
        assert np.array_equal(origin, run.origins)
    obs = []
    for h in range(4):
        if absent.any():
            u = sum_exact(hi[h, absent])
            a = sum_exact(lo[h, ~absent])
            z = u/(u+a)
            assert z <= F(note["upper"][h]) <= F(1, 40)
            obs.append(rounded_up(z))
        else:
            obs.append(0.)
    assert note["unopened"] == int(absent.sum())
    assert note["whole_skips"] * run.width <= note["unopened"]
    return obs


def entry(run, writer, mpfr, nominal, offset):
    core = run.log
    t0 = core["traffic"]
    before = digest(run.output)
    note = certify(run)
    obs = check_mass(run, writer, mpfr, note)
    actual = note["traffic"]
    assert before == core["output_sha256"] == digest(run.output)
    r = dict(nominal=nominal, offset=offset, visible=run.n, primary_K_B=t0["K_B"],
             K_B=actual["K_B"], extra_K_B=note["extra_K_B"],
             original_rows=actual["key_rows"], extra_rows=note["extra_K_rows"],
             unopened=note["unopened"], whole_skips=note["whole_skips"],
             primary_proposals=core["random"]["proposals"], source_bits=core["random"]["random_bits"],
             prefix_B=[actual["K_terms_B"][key] for key in ("prefix_1", "prefix_2")],
             stage_skips=note.get("remaining_by_stage"), ticks=note.get("ticks"),
             raw_digest=actual["address_sha256"]["K_rows"], output_sha256=before,
             mark_stop=core["stops"], reason=note["reason"], upper=note["upper"], observed=obs)
    assert r["K_B"] >= r["primary_K_B"] and max(obs) <= max(note["upper"])
    return r, note


def walk(raw, case, out, mpfr, offsets=None):
    k, v, windows, source = trajectory(raw, case)
    targets = tuple(int(pos[i]) for _, _, pos in windows for i in OFFSETS)
    assert checksum(BANK) == json.loads(BANK.with_name("calibration.json").read_bytes())["bank_sha256"]
    writer = Writer(len(k), BANK.read_bytes(), targets)
    out.mkdir(exist_ok=True, parents=True)
    chosen = sorted(set(offsets)) if offsets else None
    if chosen:
        assert 0 <= chosen[0] and chosen[-1] < 384
    file = out / (case+"-mass"+("-sample" if chosen else "")+".jsonl")
    with file.open("w") as stream:
        for nominal, qs, positions in windows:
            for offset, q in enumerate(qs):
                n = int(positions[offset])+1
                grow(writer, k, v, n)
                if chosen and offset not in chosen:
                    continue
                phase = phase_for(n-1, targets)
                run = Run(writer, decode(q), phase, seed_for(n))
                r, note = entry(run, writer, mpfr, nominal, offset)
                if chosen or offset in OFFSETS:
                    save(out / f"{case}-{nominal}-{offset}-mass.json", dict(
                        source=source, bank=checksum(BANK), row=r, detail=note))
                if chosen or offset%32 == 0 or offset == 383 or r["reason"] != "refined":
                    print(case, nominal, offset, r["reason"], r["K_B"], "vs", n*256,
                          r["upper"], r["observed"], r["stage_skips"], r["whole_skips"], flush=True)
                stream.write(json.dumps(r, sort_keys=True, allow_nan=False)+"\n")
                stream.flush()
    print("complete", file, checksum(file), flush=True)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--case", default="pg19-65536")
    p.add_argument("--mpfr", type=Path, required=True)
    p.add_argument("--offsets", type=int, nargs="+")
    args = p.parse_args()
    walk(args.raw, args.case, args.out, args.mpfr, args.offsets)
