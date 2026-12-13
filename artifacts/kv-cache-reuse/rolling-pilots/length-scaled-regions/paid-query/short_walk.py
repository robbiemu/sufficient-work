"""Transpose only the needed true digits of the old latent uniforms into a forward wire."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json

import numpy as np

from short import ShortRun, query
from aggregate import EVIDENCE, stream
from calibrate import BANK, OFFSETS
from deferred_replay import Forward
from dyadic_index import Writer
from inputs import checksum, decode, digest
from issue import Run
from lifecycle import grow, trajectory
from replay_paid import phase_for, seed_for


class Encoder:
    def __init__(self, completed, meter):
        self.full, self.meter = completed, meter
        self.paid = {}
        self.wire = bytearray()
        self.buffer = self.held = 0

    @property
    def available(self):
        return (-self.held) % 64

    def take(self, width, *, gap=False):
        assert not gap
        row = self.row
        h = self.full._handles[row]
        before = self.paid.get(row, 0)
        used = before+width
        # Force the exact unconditional U prefix from the reference band.
        # These extra audit bits do not enter the tested reader.
        while True:
            a = (h.band.lower << h.size) + h.band.span*h.prefix
            b = a+h.band.span
            shift = h.band.grid+h.size
            v = (a << used) >> shift
            if v == (b << used) >> shift:
                break
            self.full.interval(row, max(h.size+32, used+32))
        self.paid[row] = used
        value = v & ((1 << width)-1)
        self.buffer = (self.buffer << width) | value
        self.held += width
        self.meter.mark_bits += width
        self.meter.random_bits = ((self.meter.mark_bits+63)//64)*64
        while self.held >= 64:
            self.held -= 64
            self.wire.extend((self.buffer >> self.held).to_bytes(8, "big"))
            self.buffer &= (1 << self.held)-1
        return value

    def finish(self):
        if self.held:
            self.wire.extend((self.buffer << (64-self.held)).to_bytes(8,"big"))
        return bytes(self.wire)


class Compiler(ShortRun):
    def __init__(self, w, q, phase, completed):
        self.full = completed
        super().__init__(w, q, phase, seed=0)

    def sparse(self, phase):
        self.enc = self.tape._entropy = Encoder(self.full, self.tape._meter)
        handle = self.tape._handle

        def labelled(row):
            self.enc.row = int(row)
            return handle(row)

        self.tape._handle = labelled
        super().sparse(phase)


def matched(a, b):
    assert np.array_equal(a.output.view("<u4"), b.output.view("<u4"))
    assert a.stops == b.stops and a.grid == b.grid
    assert a.log["issued"] == b.log["issued"] and a.log["dense_reason"] == b.log["dense_reason"]
    for x, y in zip(a.events, b.events, strict=True):
        for v, u in zip(x, y, strict=True):
            if isinstance(v, np.ndarray) and v.dtype == np.float32:
                v, u = v.view("u4"), u.view("u4")
            assert np.array_equal(v, u)
    for s, t in zip(a.log["attempts"], b.log["attempts"], strict=True):
        assert s["checks"] == t["checks"]


def one(w, q, base, phase):
    ref = Run(w, q, phase, seed_for(w.n))
    completed = ref.tape.complete(w.m)
    assert digest(np.asarray(completed)) == base["mark_sha256"]
    assert ref.log["output_sha256"] == base["output_sha256"]
    encoder = Compiler(w, q, phase, completed)
    wire = encoder.enc.finish()
    forward = Forward(wire)
    live = query(w, q, phase, bit_source=forward)
    matched(ref, live)
    matched(encoder, live)
    assert live.log["traffic"] == encoder.log["traffic"]
    log = live.log
    t = log["traffic"]
    assert t["V_B"] == base["V_B"] == base["split_V_B"]
    assert len(wire) == forward.pos and 8*len(wire) == log["random"]["random_bits"]
    assert log["random"]["gap_bits"] == 0 and log["random"]["mark_bits"] == sum(encoder.enc.paid.values())
    assert not log["random"]["requires_dense"]
    assert live.tape.receipt() == log["random"]
    assert all(live.marks[i-1] == completed[i] for i in live.access.key_rows
               if log["issued"] and 0 < i < w.m)
    return dict(offset=base["offset"], issued=int(log["issued"]), tape=base["mark_sha256"],
                output=log["output_sha256"], trace=sha256(json.dumps(log["attempts"],sort_keys=True).encode()).hexdigest(),
                wire=sha256(wire).hexdigest(), bits=len(wire)*8, addressed=t["address_sha256"],
                joint=t["joint_B"], priced=log["joint_plus_source_B"], split=base["split_joint_B"],
                k=t["K_terms_B"], norm=t["norm_B"], values=t["V_B"], guard=max(log["rms_upper"]),
                checks=len(live.events), visits=live.counters["endpoint_visits"])


def replay(raw, out, case, start, end):
    k, v, windows, _ = trajectory(raw, case)
    targets = tuple(int(ps[i]) for _, _, ps in windows for i in OFFSETS)
    w = Writer(len(k), BANK.read_bytes(), targets)
    assert checksum(BANK) == json.loads(BANK.with_name("calibration.json").read_bytes())["bank_sha256"]
    _, qs, pos = windows[0]
    size = 1152 if case == "nested" else 384
    original = [json.loads(line) for line in stream(EVIDENCE/"walk", f"{case}-0-{size}").splitlines()]
    out.mkdir(parents=True, exist_ok=True)
    with (out/f"{case}-{start}-{end}.jsonl").open("w") as f:
        for t in range(end):
            n = int(pos[t])+1
            grow(w, k, v, n)
            if t < start:
                continue
            row = one(w, decode(qs[t]), original[t], phase_for(n-1, targets))
            print(json.dumps(row, sort_keys=True, allow_nan=False), file=f, flush=True)
            if t % 32 == 0 or t == end-1:
                print(case, t, row["joint"], row["priced"], row["split"], row["bits"], flush=True)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--case", required=True, choices=("pg19-16384", "ruler-16384", "nested"))
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--end", type=int, default=384)
    a = p.parse_args()
    assert 0 <= a.start < a.end <= 384
    replay(a.raw, a.out, a.case, a.start, a.end)
