"""Build the companion bytes, compare every decoded field, run through packed_query."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import zlib

import numpy as np

from packed import Alias, packed_query, restore
from short_walk import Compiler, Forward, Run, matched, seed_for, phase_for
from calibrate import BANK, OFFSETS
from dyadic_index import Writer
from lifecycle import trajectory, grow
from inputs import checksum, decode, digest, save


def one(w, alias, q, phase, t):
    ref = Run(w, q, phase, seed_for(w.n))
    completed = ref.tape.complete(w.m)
    encoder = Compiler(w, q, phase, completed)
    wire = encoder.enc.finish()
    forward = Forward(wire)
    packed = packed_query(w, alias, q, phase, bit_source=forward)
    matched(ref, packed)
    matched(encoder, packed)
    assert forward.pos == len(wire)
    b, c = encoder.log, packed.log
    assert b["random"]["random_bits"] == c["random"]["random_bits"] == 8*len(wire)
    assert b["traffic"]["address_sha256"] == c["traffic"]["address_sha256"]
    terms = c["traffic"]["K_terms_B"]
    assert terms["packets"]+terms["alias_directory"] == alias.extents[-1]["read_B"]
    assert terms["prefix_1"] == 0
    return dict(offset=t, k=terms, joint=c["traffic"]["joint_B"], priced=c["joint_plus_source_B"],
                wire=sha256(wire).hexdigest(), tape=digest(np.asarray(completed)), output=c["output_sha256"],
                issued=int(c["issued"]), guard=max(c["rms_upper"]), checks=len(packed.events))


def run(raw, case, out, all_calls):
    k, v, windows, source = trajectory(raw, case)
    targets = tuple(int(ps[i]) for _, _, ps in windows for i in OFFSETS)
    assert checksum(BANK) == json.loads(BANK.with_name("calibration.json").read_bytes())["bank_sha256"]
    w = Writer(len(k), BANK.read_bytes(), targets)
    alias = Alias()
    _, qs, pos = windows[0]
    trials = []
    for i in range(384):
        old = w.m
        grow(w, k, v, int(pos[i])+1)
        if old != w.m:
            alias.publish(w)
            pages = w.m//128
            a = restore(alias.directory, alias.parts)
            b = (w.base, w.rails[:pages], w.balls[:pages], w.stages[0][:w.m])
            assert all(x.tobytes() == y.tobytes() for x, y in zip(a, b, strict=True))
            record = alias.extents[-1]
            record.update(offset=i, sha256=sha256(alias.directory+b"".join(alias.parts)).hexdigest(),
                          decoded=sha256(b"".join(x.tobytes() for x in a)).hexdigest(),
                          original_B=33024+512*pages+((4*pages+127)//128)*128+32*w.m)
            print(case, i, record["read_B"], record["original_B"], record["coded"], flush=True)
        if i in OFFSETS or all_calls:
            trials.append(one(w, alias, decode(qs[i]), phase_for(w.n-1, targets), i))
        if i % 64 == 0:
            print(case, i, len(trials), flush=True)
    result = dict(case=case, source_sha256=source, zlib=zlib.ZLIB_RUNTIME_VERSION,
                  writer=dict(alias.bill), extents=alias.extents, live=trials)
    out.mkdir(parents=True, exist_ok=True)
    save(out/(case+".json"), result)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--case", required=True, choices=("pg19-16384","ruler-16384","nested"))
    p.add_argument("--all", action="store_true")
    a = p.parse_args()
    run(a.raw, a.case, a.out, a.all)
