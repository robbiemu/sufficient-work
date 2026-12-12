"""Post hoc lookahead control. Stage last call's first-prefix lines one call early.

The writer and issuing policy are unchanged. The backing buffer sees both
prefetched and subsequent on-demand addresses. The inner demand buffer
continues to give the controller only lines it requested. A second program
recomputes the physical union from recorded line masks and original hashes.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from bounds import LineBuffer
from calibrate import BANK, OFFSETS
from dyadic_index import Writer
from inputs import checksum, decode
from issue import Run
from lifecycle import grow, trajectory
from replay_paid import phase_for, seed_for


class Staging:
    """Look like the original line array to a demand buffer."""
    def __init__(self, writer, addresses):
        self.backing = LineBuffer()
        self.source = writer.stages[0][:writer.m].reshape(-1, 4, 32)
        self.shape, self.dtype = self.source.shape, self.source.dtype
        self.backing.take(self.source, addresses)
        self.predicted = self.backing.ids
        assert np.array_equal(self.predicted, addresses)

    def __getitem__(self, addresses):
        return self.backing.take(self.source, addresses)


class Demand(LineBuffer):
    def __init__(self, staged):
        super().__init__()
        self.staged = staged

    def take(self, source, addresses):
        # The sealed page allocator is fixed throughout one decode window.
        # Adjacent seals may append pages, with no rewrites of earlier rows.
        assert np.shares_memory(source, self.staged.source)
        assert source.shape[0] >= self.staged.shape[0]
        self.staged.source = source
        self.staged.shape = source.shape
        return super().take(self.staged, addresses)


class Lookahead(Run):
    def __init__(self, writer, query, staged):
        self.demand = Demand(staged)
        super().__init__(writer, query, phase_for(writer.n-1, writer.targets), seed_for(writer.n))

    def sparse(self, phase):
        self.access.prefix_buffers[0] = self.demand
        super().sparse(phase)


def record(run, size, off):
    ids = run.demand.ids
    stage = run.demand.staged
    log = run.log
    bill = log["traffic"]
    assert len(ids)*128 == bill["K_terms_B"]["prefix_1"]
    assert np.array_equal(stage.backing.ids, np.union1d(ids, stage.predicted))
    # Little-endian bits within each byte, one bit per aligned backing line.
    mask = np.zeros(run.m//4, dtype="u1")
    mask[ids] = 1
    payload = np.packbits(mask, bitorder="little").tobytes()
    unused = 128*(len(stage.backing.ids) - len(ids))
    return dict(nominal=size, offset=off, visible=run.n, first_mask=payload.hex(),
                predicted_B=128*len(stage.predicted), unused_B=unused,
                physical_prefix_1_B=128*len(stage.backing.ids),
                joint_B=bill["joint_B"]+unused, issued=log["issued"],
                random_bits=log["random"]["random_bits"], output_sha256=log["output_sha256"],
                trace_sha256=sha256(json.dumps(log["attempts"], sort_keys=True).encode()).hexdigest(),
                address_sha256=bill["address_sha256"])


def walk(raw, case, out, stop):
    k, v, windows, _ = trajectory(raw, case)
    targets = tuple(int(pos[i]) for _, _, pos in windows for i in OFFSETS)
    assert checksum(BANK) == json.loads(BANK.with_name("calibration.json").read_bytes())["bank_sha256"]
    writer = Writer(len(k), BANK.read_bytes(), targets)
    out.mkdir(exist_ok=True, parents=True)
    path = out/(case+"-prefetch.jsonl")
    limit = 384 * len(windows) if stop is None else stop
    assert 0 < limit <= 384*len(windows)
    with path.open("w") as stream:
        for j, (size, qs, pos) in enumerate(windows):
            for off in range(384):
                cursor = j*384+off
                if cursor >= limit:
                    break
                grow(writer, k, v, int(pos[off])+1)
                if off == 0:
                    # Known finite episodes. No lookahead through a text gap.
                    stage = Staging(writer, np.empty(0, dtype="i8"))
                assert writer.page == 128 and not writer.disabled
                run = Lookahead(writer, decode(qs[off]), stage)
                data = record(run, size, off)
                stream.write(json.dumps(data, sort_keys=True, allow_nan=False)+"\n")
                stream.flush()
                if off % 64 == 0 or off in OFFSETS:
                    print(case, size, off, data["predicted_B"], data["unused_B"], flush=True)
                if off < 383 and cursor+1 < limit:
                    # Actual copy now, before the next append, query or draw.
                    stage = Staging(writer, run.demand.ids)
    print("complete", path, checksum(path), flush=True)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--case", required=True)
    p.add_argument("--stop", type=int, help="short fixture in a separate directory")
    args = p.parse_args()
    walk(args.raw, args.case, args.out, args.stop)
