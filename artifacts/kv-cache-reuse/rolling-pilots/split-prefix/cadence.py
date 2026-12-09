#!/usr/bin/env python3
"""Matched split-prefix publication and warm-query ledger on 22 opened offsets."""
import json
from pathlib import Path

import numpy as np

import screen
from lifetime import schedule

old, OUT, SRC = screen.old, screen.OUT, screen.SOURCES


def main():
    p = OUT/"smollm3-pg19-65536-L17-G0.json"
    endpoints = json.loads(p.read_text())
    capture, _, archive_sha = screen.transfer.verify_case(
        screen.CAPTURES,"smollm3","pg19-65536",17)
    assert archive_sha == endpoints["archive_sha256"]
    _, phases, dev = screen.old_receipts("smollm3","pg19-65536",17)
    with np.load(capture,allow_pickle=False) as z:
        pos = z["query_positions"]
        q = old.prior.decode(z["q"][:,:4])
        k,v = z["k"][:,0].copy(),z["v"][:,0].copy()
    writer = old.Writer(old.load_producer(screen.P))
    for m in sorted(phases):
        result = writer.advance(k,v,m)
        assert result["index_and_backing_B"] == phases[m]["progressive"]
    boxes, starts, ends = screen.terminal.payload_atlas(writer)
    boxes.update(screen.shallow(writer))
    atlas = boxes,starts,ends
    keys = old.prior.decode(k)
    frozen = json.loads((SRC/"transfer-freeze.json").read_text())
    offsets = frozen["offsets"]["repeated_seals"]
    paid = {r["offset"]:r for r in json.loads((OUT/"paid.json").read_text())["replays"]}
    matched = []
    for r in dev:
        off = r["offset"]
        if off not in offsets:
            continue
        assert r["pool"] + r["tail"] == int(pos[off])+1
        record = screen.query(q[off],keys,r,("smollm3","pg19",65536,17,0),phases,atlas)
        charge = record["variants"]["base2-checkpoint8"]["paid_K_B"]
        if off in paid:
            assert paid[off]["paid_K_B"] == charge
        matched.append(dict(offset=off,paid_K_B=charge,signed_K_B=r["signed_K_B"],
                            progressive_K_B=r["paid_K_B"],physical_endpoint_checked=off in paid))
    matched.sort(key=lambda r:r["offset"])
    assert [r["offset"] for r in matched] == sorted(offsets)
    prior_writer = json.loads((SRC/"lifetime.json").read_text())["writer"]
    dirs = endpoints["additional_directory_publication"]["8"]
    assert [x["pool"] for x in dirs] == [x["pool"] for x in prior_writer]
    publisher = [dict(
        base,
        candidate_fused_write_B=base["candidate_fused_write_B"]+changed["append_B"],
        candidate_unbuffered_directory_read_B=base["candidate_unbuffered_directory_read_B"]+
            changed["prior_line_read_B"],
        candidate_sealed_K_B=base["candidate_sealed_K_B"]+changed["sealed_B"],
    ) for base,changed in zip(prior_writer,dirs)]
    ledger = schedule(matched,set(offsets),publisher)
    ledger["saving_vs_progressive_query_B"] = sum(r["progressive_K_B"]-r["paid_K_B"] for r in matched)
    result = dict(ledger=ledger,writer=publisher,rows=matched,source_sha256=old.prior.digest(Path(__file__)),
                  screen_sha256=old.prior.digest(Path(screen.__file__)),archive_sha256=archive_sha)
    (OUT/"cadence.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(json.dumps(ledger,sort_keys=True),flush=True)


if __name__ == "__main__":
    main()
