#!/usr/bin/env python3
"""Count internal repeated byte-stream slices in the development split replay."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np


PACKET = Path("artifacts/kv-cache-reuse/rolling-pilots/split-prefix")
LINE = 128
TERMS = {"base": "base_B", "plane3": "third_B", "fine": "fine_B", "rank": "rank_B",
         "locators": "checkpoint_directory_B"}


class Observe:
    def __init__(self, data):
        self.data = data
        self.lines = Counter()
        self.sliced_B = 0

    def __len__(self):
        return len(self.data)

    def __getitem__(self, key):
        assert key.step is None
        first, last, _ = key.indices(len(self.data))
        if first < last:
            self.lines.update(range(first // LINE, (last + LINE - 1) // LINE))
            self.sliced_B += last - first
        return self.data[key]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(PACKET))
    import paid

    archive_sha = paid.prior.digest(args.archive)
    assert archive_sha == paid.prior.TEST_SHA
    tape_source = PACKET.parent / "progressive-prefix" / "cadence.jsonl"
    saved = {r["offset"]: r for r in map(json.loads, tape_source.read_text().splitlines())}
    with np.load(args.archive, allow_pickle=False) as capture:
        pos = capture["query_positions"]
        q = paid.prior.decode(capture["q"][:, :4])
        k, v = capture["k"][:, 0].copy(), capture["v"][:, 0].copy()
    writer = paid.SplitWriter(paid.old.load_producer(paid.P))
    reports = []
    for off in (0, 127, 255, 383):
        prior = saved[off]
        m, n = prior["pool"], int(pos[off]) + 1
        writer.advance(k, v, m)
        if off not in (0, 383):
            continue
        row = dict(model="smollm3", workload="pg19", nominal=65536, layer=17, group=0,
                   position=n-1, offset=off, m=m, n=n,
                   replicas=[dict(stops={"entry": {"levels": prior["stop"]}},
                                  shared_mark_sha256=prior["mark_sha256"])])
        signed = dict(signed_selective=dict(transcript=prior["transcript"],
                                            total_K_B=prior["signed_query_B"]))
        observe = {name: Observe(getattr(writer, name)) for name in TERMS}
        for name, stream in observe.items():
            setattr(writer, name, stream)
        try:
            z = paid.run_query(writer, q[off], k, v, row, signed)
        finally:
            for name, stream in observe.items():
                setattr(writer, name, stream.data)
        stats = {}
        for name, stream in observe.items():
            distinct, accesses = len(stream.lines), sum(stream.lines.values())
            assert distinct * LINE == z[TERMS[name]]
            stats[name] = dict(unique_B=distinct * LINE, all_slices_line_B=accesses * LINE,
                               repeated_slice_line_B=(accesses - distinct) * LINE,
                               requested_subline_payload_B=stream.sliced_B)
        reports.append(dict(offset=off, unique_key_B=z["paid_K_B"],
                            hypothetical_K_B_without_same_call_line_retention=z["paid_K_B"] +
                            sum(s["repeated_slice_line_B"] for s in stats.values()),
                            named_scratch_payload_B=sum(z["work"]["scratch"].values()), streams=stats))
    args.output.write_text(json.dumps(dict(archive_sha256=archive_sha, rows=reports,
                                           script_sha256=paid.prior.digest(Path(__file__))),
                                      sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
