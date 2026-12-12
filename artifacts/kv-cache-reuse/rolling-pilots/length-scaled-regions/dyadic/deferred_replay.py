"""Compare two schedules on a common finite tape.

The compiler has the original seeded tape. The paid replay gets only a
forward stream with 64-bit purchases. Its code can also run on fresh bits.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from calibrate import BANK, OFFSETS
from deferred import BITS, DeferredRun
from dyadic_index import Writer
from inputs import checksum, decode, save
from issue import LIMIT, Run
from lifecycle import trajectory, grow
from replay_paid import phase_for, seed_for


class Record(Run):
    """The original, eager reader, instrumented only for logical gap requests."""
    def sparse(self, phase):
        self.gaps = []
        raw = self.tape._entropy.take

        def trace(width, *, gap=False):
            value = raw(width, gap=gap)
            if gap:
                self.gaps.append((width, value))
            return value

        self.tape._entropy.take = trace
        super().sparse(phase)


class Pack:
    """Test harness. Transpose only the demanded prefixes of independent lanes."""
    def __init__(self, reference, meter):
        self.gaps = iter(reference.gaps)
        self.handles = dict(reference.tape._marks.items())
        self.meter = meter
        self.row = None
        self.paid = {}
        self.wire = bytearray()
        self.available = self.buffer = 0

    def take(self, width, *, gap=False):
        if gap:
            expected, value = next(self.gaps)
            assert expected == width
            self.meter.gap_bits += width
        else:
            handle = self.handles[self.row]
            used = self.paid.get(self.row, 0) + width
            assert used <= handle.size
            value = (handle.prefix >> (handle.size-used)) & ((1 << width)-1)
            self.paid[self.row] = used
            self.meter.mark_bits += width
        assert 0 <= value < 1 << width
        self.buffer = (self.buffer << width) | value
        self.available += width
        while self.available >= 64:
            self.available -= 64
            self.wire.extend((self.buffer >> self.available).to_bytes(8, "big"))
            self.buffer &= (1 << self.available)-1
        return value

    def finish(self):
        assert next(self.gaps, None) is None
        assert self.paid.keys() == self.handles.keys()
        if self.available:
            self.wire.extend((self.buffer << (64-self.available)).to_bytes(8, "big"))
        return bytes(self.wire)


class Encode(DeferredRun):
    """The archive encoder has instrumentation unavailable to the tested reader."""
    def __init__(self, reference, writer, phase):
        self.reference = reference
        super().__init__(writer, reference.q, phase, 0)

    def sparse(self, phase):
        self.pack = Pack(self.reference, self.tape._meter)
        self.tape._entropy = self.pack
        orig = self.tape._handle

        def label(row):
            self.pack.row = int(row)
            return orig(row)

        self.tape._handle = label
        super().sparse(phase)


class Forward:
    """No branching on the source length. Consumption is checked after the call."""
    def __init__(self, payload):
        self.payload = payload
        self.pos = 0

    def getrandbits(self, k):
        assert k > 0 and k % 64 == 0
        block = self.payload[self.pos:self.pos + k//8]
        assert len(block)*8 == k
        self.pos += len(block)
        return int.from_bytes(block, "big")


def same(left, right):
    # Include gate diagnostics, exact K and V, row and line hashes, fallback
    # decisions, all trial outputs, hit, heavy, and first-entry witnesses.
    def core(r):
        return {k: v for k, v in r.log.items() if k not in ("seed", "random", "joint_plus_source_B")}
    assert core(left) == core(right)
    assert np.array_equal(left.output.view("u4"), right.output.view("u4"))
    for seq1, seq2 in ((left.events, right.events), (left.bands, right.bands)):
        for event1, event2 in zip(seq1, seq2, strict=True):
            for x, y in zip(event1, event2, strict=True):
                if isinstance(x, np.ndarray) and x.dtype == np.float32:
                    x, y = x.view("u4"), y.view("u4")
                assert np.array_equal(x, y)


def paired(writer, q, phase, nominal, offset):
    eager = Record(writer, q, phase, seed_for(writer.n))
    assert writer.n <= LIMIT and not eager.log["random"]["requires_dense"]
    encoder = Encode(eager, writer, phase)
    same(eager, encoder)
    wire = encoder.pack.finish()
    # This run has fresh staging, a fresh entropy reservoir and no reference
    # or encoder capability. It reads every physical bit in the paired stream.
    stream = Forward(wire)
    lazy = DeferredRun(writer, q, phase, bit_source=stream)
    same(eager, lazy)
    a, b = eager.log["random"], lazy.log["random"]
    assert len(wire) == stream.pos and b["random_bits"] == stream.pos*8
    assert a["gap_bits"] == b["gap_bits"] and a["proposals"] == b["proposals"]
    assert b["gap_bits"] + b["mark_bits"] + b["unused_reservoir_bits"] == b["random_bits"]
    assert b["mark_bits"] == sum(encoder.pack.paid.values())
    assert b["random_bits"] <= a["random_bits"]
    short = sum(x == BITS for x in encoder.pack.paid.values())
    return dict(nominal=nominal, offset=offset, visible=writer.n, seed=seed_for(writer.n),
                proposals=a["proposals"], partial=short, full=a["proposals"]-short,
                eager_bits=a["random_bits"], gap_bits=b["gap_bits"], mark_bits=b["mark_bits"],
                deferred_bits=b["random_bits"], deferred_joint_B=lazy.log["joint_plus_source_B"],
                wire_sha256=sha256(wire).hexdigest(), issued=lazy.log["issued"],
                output_sha256=lazy.log["output_sha256"],
                trace_sha256=sha256(json.dumps(lazy.log["attempts"], sort_keys=True).encode()).hexdigest(),
                address_sha256=lazy.log["traffic"]["address_sha256"]), b


def walk(raw, case, out, wanted=None, start=0, end=None):
    k, v, windows, source = trajectory(raw, case)
    targets = tuple(int(pos[i]) for _, _, pos in windows for i in OFFSETS)
    assert checksum(BANK) == json.loads(BANK.with_name("calibration.json").read_bytes())["bank_sha256"]
    writer = Writer(len(k), BANK.read_bytes(), targets)
    out.mkdir(exist_ok=True, parents=True)
    end = 384*len(windows) if end is None else end
    assert 0 <= start < end <= 384*len(windows)
    stem = f"{case}-source-{start}-{end}" + ("-sample" if wanted else "")
    file = out/(stem+".jsonl")
    with file.open("w") as stream:
        for window, (nominal, qs, pos) in enumerate(windows):
            for off, q in enumerate(qs):
                cursor = window*384+off
                if cursor >= end:
                    break
                n = int(pos[off])+1
                grow(writer, k, v, n)
                if cursor < start or (wanted and off not in wanted):
                    continue
                row, receipt = paired(writer, decode(q), phase_for(n-1, targets), nominal, off)
                if off in OFFSETS or wanted:
                    save(out/f"{case}-{nominal}-{off}-source.json",
                         dict(source=source, bank=checksum(BANK), row=row, receipt=receipt))
                if off % 32 == 0 or wanted or off in OFFSETS or not row["issued"]:
                    print(case, nominal, off, row["eager_bits"], row["deferred_bits"],
                          row["deferred_joint_B"], row["partial"], row["full"], flush=True)
                stream.write(json.dumps(row, sort_keys=True, allow_nan=False)+"\n")
                stream.flush()
    print("complete", file, checksum(file), flush=True)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--case", default="pg19-65536")
    p.add_argument("--offsets", type=int, nargs="+")
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--end", type=int)
    args = p.parse_args()
    walk(args.raw, args.case, args.out, args.offsets, args.start, args.end)
