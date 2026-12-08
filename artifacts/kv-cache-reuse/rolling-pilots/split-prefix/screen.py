#!/usr/bin/env python3
"""Terminal diagnostic for splitting the fixed 3-bit prefix."""
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
from pathlib import Path
import sys

import numpy as np

PACKET = Path(__file__).resolve().parent
SOURCES = PACKET.parent / "progressive-prefix"
sys.path.insert(0, str(SOURCES))
import progressive_rows as old
import progressive_cadence as terminal
import transfer

P = SOURCES / "row_reader.py"
CAPTURES = Path(os.environ.get("K_SPLIT_RAW", "."))
OUT = Path(os.environ.get("K_SPLIT_OUT", PACKET))
prior, ref, wire = old.prior, old.ref, old.wire
PAGE, D, ROW, LINE, GRID = old.PAGE, old.D, old.ROW, old.LINE, old.GRID
BAND = old.ROWS_PER_FINE_LINE
CHECKPOINT_B = 2
END = len(GRID)


def low_high(producer, header, codes, depth):
    """Use the existing eight-bin cut values at any coarser resolution."""
    extrema = prior.decode(np.frombuffer(header, dtype="<u2").reshape(2, D))
    cuts = producer.endpoints(*extrema)
    stride = 1 << (3-depth)
    low_idx = codes * stride
    high_idx = (codes + 1) * stride
    cols = np.arange(D)
    lo = np.where(low_idx == 0, extrema[0], prior.down(cuts[low_idx, cols]))
    hi = np.where(high_idx == 8, extrema[1], prior.up(cuts[high_idx, cols]))
    return lo, hi


def shallow(writer):
    arrays = np.empty((2, 2, writer.pool, D))
    for page in range(writer.pool // PAGE):
        start = page * old.BASE_B
        header = bytes(writer.base[start:start + old.HEADER_B])
        data = bytes(writer.base[start + old.HEADER_B:start + old.BASE_B])
        _, _, codes = writer.producer.boxes(header, data)
        for depth in (1, 2):
            arrays[depth-1, :, page*PAGE:(page+1)*PAGE] = low_high(
                writer.producer, header, codes >> (3-depth), depth)
    return {d: (lo, hi, np.maximum(np.abs(lo).max(1), np.abs(hi).max(1)))
            for d, (lo, hi) in enumerate(arrays, 1)}


def line_ids(mask, granularity):
    rows = np.flatnonzero(mask)
    return np.unique(rows // granularity).tolist()


def locators(mask, spacing):
    # At spacing 1 each record stores the start of one row. At spacing
    # BAND it stores the start of the eight rows bought with a third-plane line.
    return line_ids(mask, spacing * LINE // CHECKPOINT_B)


def row_directory_capacity(m, spacing):
    return old.ceil_line(m // spacing * CHECKPOINT_B)


def row_directory_publication(pools, spacing):
    state = []
    old_bytes = 0
    for m in sorted(pools):
        bytes_now = m // spacing * CHECKPOINT_B
        first_line = old_bytes // LINE
        changed = (old.ceil_line(bytes_now) // LINE - first_line) * LINE
        state.append(dict(pool=m, sealed_B=old.ceil_line(bytes_now), append_B=changed,
                          prior_line_read_B=LINE * int(old_bytes % LINE != 0)))
        old_bytes = bytes_now
    return state


def old_receipts(model, history, layer):
    if (model, history, layer) == ("smollm3", "pg19-65536", 17):
        dev = json.loads((SOURCES/"progressive-rows.json").read_text())
        cadence = [json.loads(line) for line in (SOURCES/"progressive-cadence.jsonl").read_text().splitlines()]
        signed = json.loads((SOURCES/"lifetime.json").read_text())["writer"]
        phases = {r["pool"]: {"progressive":r["candidate_sealed_K_B"],
                              "signed":r["signed_sealed_K_B"]}
                  for r in signed}
        return dev["queries"], phases, cadence
    data = json.loads((SOURCES/"transfer"/f"{model}-{history}-L{layer:02}-G0.json").read_text())
    return data["rows"], {int(m):v for m,v in data["phase"].items()}, None


def query(q, dense_words, reference, identity, phase, atlas):
    boxes, starts, ends = atlas
    m, tail = reference["pool"], reference["tail"]
    offset, levels = reference["offset"], np.asarray(reference["stops"])
    n = m + tail
    signed_K = reference["signed_K_B"]
    old_K = reference["paid_K_B"]
    fallback = bool(np.any(levels == END))
    assert fallback == reference.get("fallback", False)
    common_V = reference["common_V_B"]
    result = dict(offset=offset, pool=m, tail=tail, stops=levels.tolist(), fallback=fallback,
                  signed_K_B=signed_K, progressive_K_B=old_K, common_V_B=common_V,
                  transcript=reference["transcript"], variants={})
    if fallback:
        for b, spacing in ((2, 1), (2, BAND), (1, BAND)):
            row_dir = row_directory_capacity(m, spacing)
            paid = phase[m]["progressive"] + row_dir + tail*ROW
            result["variants"][f"base{b}-checkpoint{spacing}"] = dict(
                paid_K_B=paid, margin_B=signed_K-paid, saving_vs_progressive_B=old_K-paid,
                row_directory_B=row_dir, published_B=phase[m]["progressive"]+row_dir)
        return result
    marks = ref.ClockForest(ref.dyadic_roots(m), ref.seed_for((*identity, n-1), 0)).complete(m)
    k = dense_words[:n]
    dense = q @ k.T / math.sqrt(D)
    dlo, dhi = prior.scores(q, k)
    winners = dense.argmax(1)
    pivlo = dlo[np.arange(len(q)), winners]
    assert np.all((dhi >= pivlo[:, None]).sum(1) == 1)
    w = np.exp(dense - dense.max(1, keepdims=True))
    entries = np.searchsorted(-GRID, -w[:, :m] / marks)
    entries = np.where(entries <= levels[:, None], entries, END)
    assert prior.transcript(entries, w[:, :m] >= GRID[levels, None]) == reference["transcript"]
    masks, pivot = {}, {}
    upper = np.full((len(q), m), np.inf)
    for d in range(1, 5):
        upper = np.minimum(upper, terminal.box_upper(q, boxes[d], m))
        assert np.all(upper >= dhi[:, :m])
        masks[d], _ = terminal.sampled_proposals(upper, pivlo, marks, levels)
        pivot[d] = (upper >= pivlo[:, None]).any(0)

    assert all(np.all(masks[d] | ~masks[d+1]) for d in range(1, 4))
    assert np.all(masks[4] | ~(entries < END).any(0))
    reveal = masks[4] | pivot[3]
    rank_lines = terminal.rank_lines(starts, ends, reveal)
    line4 = line_ids(masks[3], BAND)
    assert prior.sha(np.packbits(reveal, bitorder="little").tobytes()) == reference["rank_row_mask_sha256"]
    assert terminal.lines_hash(line4) == reference["fine_line_ids_sha256"]
    assert terminal.lines_hash(rank_lines) == reference["rank_line_ids_sha256"]
    assert len(rank_lines)*LINE == reference["rank_B"] and len(line4)*LINE == reference["fine_B"]
    result.update(pivot_winners=winners.tolist(), pivot_rows_at_each_depth={d:int(x.sum()) for d,x in pivot.items()},
                  sample_proposals_at_each_depth={d:int(x.sum()) for d,x in masks.items()},
                  base3_floor_max_saving_B=16*m-reference["fine_B"])
    pivot_rank = terminal.rank_lines(starts, ends, pivot[3])
    for b, spacing in ((2, 1), (2, BAND), (1, BAND)):
        row_dir = row_directory_capacity(m, spacing)
        base_B = m // PAGE * old.HEADER_B + m*b*D//8
        by_plane = {d: line_ids(masks[d-1] | pivot[d-1], BAND) for d in range(b+1, 4)}
        pivot_by_plane = {d: line_ids(pivot[d-1], BAND) for d in range(b+1, 4)}
        sample_by_plane = {d: line_ids(masks[d-1], BAND) for d in range(b+1, 4)}
        addr_lines = locators(reveal, spacing)
        pivot_addr = locators(pivot[3], spacing)
        sample_addr = locators(masks[4], spacing)
        rank_dir_B = reference["directory_B"]
        paid = (base_B + rank_dir_B + tail*ROW +
                LINE*(sum(map(len,by_plane.values()))+len(line4)+len(rank_lines)+len(addr_lines)))
        result["variants"][f"base{b}-checkpoint{spacing}"] = dict(
            base_B=base_B, page_directory_B=rank_dir_B, row_directory_B=len(addr_lines)*LINE,
            addressed_plane_B={d:len(lines)*LINE for d,lines in by_plane.items()},
            fourth_B=len(line4)*LINE, rank_B=len(rank_lines)*LINE, tail_B=tail*ROW,
            paid_K_B=paid, margin_B=signed_K-paid, saving_vs_progressive_B=old_K-paid,
            published_B=phase[m]["progressive"]+row_dir,
            pivot_only_plane_B={d:len(lines)*LINE for d,lines in pivot_by_plane.items()},
            pivot_unique_plane_B={d:len(set(lines)-set(sample_by_plane[d]))*LINE
                                  for d,lines in pivot_by_plane.items()},
            pivot_only_rank_B=len(pivot_rank)*LINE, pivot_only_row_directory_B=len(pivot_addr)*LINE,
            pivot_unique_row_directory_B=len(set(pivot_addr)-set(sample_addr))*LINE,
            reveal_mask_sha256=prior.sha(np.packbits(reveal,bitorder="little").tobytes()),
            plane_line_sha256={d:terminal.lines_hash(lines) for d,lines in by_plane.items()},
            row_directory_line_sha256=terminal.lines_hash(addr_lines))
    return result


def case(job):
    model, history, layer = job
    group = 0
    archive, manifest, archive_sha = transfer.verify_case(CAPTURES, model, history, layer)
    identity = model, manifest["workload"], manifest["nominal_context"], layer, group
    reference, phases, all_dev = old_receipts(*job)
    with np.load(archive, allow_pickle=False) as z:
        pos = z["query_positions"]
        ng = z["q"].shape[1] // z["k"].shape[1]
        q = prior.decode(z["q"][:,group*ng:(group+1)*ng])
        k,v = z["k"][:,group].copy(),z["v"][:,group].copy()
    pools = np.unique((pos + 1 - 64)//PAGE*PAGE).tolist()
    writer = old.Writer(old.load_producer(P))
    for m in pools:
        got = writer.advance(k, v, m)
        assert got["index_and_backing_B"] == phases[m]["progressive"]
    boxes, starts, ends = terminal.payload_atlas(writer)
    boxes.update(shallow(writer))
    atlas = boxes, starts, ends
    keys = prior.decode(k)
    assert all(int(pos[r["offset"]])+1 == r["pool"]+r["tail"] for r in reference)
    selected = [query(q[r["offset"]],keys,r,identity,phases,atlas) for r in reference]
    pub = {spacing:row_directory_publication(pools,spacing) for spacing in (1,BAND)}
    for rows in pub.values():
        for r in rows:
            r.update(split_sealed_B=phases[r["pool"]]["progressive"]+r["sealed_B"],
                     signed_sealed_B=phases[r["pool"]]["signed"])
    data = dict(case=f"{model}-{history}",layer=layer,group=group,archive_sha256=archive_sha,
                rows=selected,additional_directory_publication=pub)
    if all_dev is not None and "--dev-cadence" in sys.argv:
        from statistics import quantiles
        frozen = json.loads((SOURCES/"transfer-freeze.json").read_text())
        panel = set(frozen["offsets"]["repeated_seals"])
        all_rows = [query(q[r["offset"]],keys,r,identity,phases,atlas) for r in all_dev]
        data["all_dev_rows"] = all_rows
        data["reproduction_schedule"] = sorted(panel)
    outfile = OUT/f"{model}-{history}-L{layer:02}-G{group}.json"
    outfile.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    for r in selected:
        if r["offset"] in (0,383):
            vals = [(k,x["margin_B"],x["saving_vs_progressive_B"]) for k,x in r["variants"].items()]
            print(data["case"],layer,r["offset"],vals,flush=True)
    return str(outfile)


def main():
    cases = [("smollm3","pg19-65536",17),("smollm3","ruler-65536",17),
             ("smollm3","ruler-65536",0),("smollm3","ruler-65536",35),
             ("qwen3","ruler-32768",13)]
    if "--dev-only" in sys.argv:
        cases = cases[:1]
    with ProcessPoolExecutor(max_workers=2) as pool:
        for path in pool.map(case,cases):
            print(path,flush=True)


if __name__ == "__main__":
    main()
