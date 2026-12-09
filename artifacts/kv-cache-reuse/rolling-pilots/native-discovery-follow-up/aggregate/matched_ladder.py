#!/usr/bin/env python3
"""Replay the signed and 2+1+1 readers on the authenticated SmolLM3 L17 G0 ladder."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np


PANEL = Path("artifacts/kv-cache-reuse/rolling-generalization")
PILOTS = Path("artifacts/kv-cache-reuse/rolling-pilots")
SPLIT = PILOTS / "split-prefix"
PROGRESSIVE = PILOTS / "progressive-prefix"
LAYER = 17
GROUP = 0
OFFSETS = (0, 127, 255, 383)
LINE, PAGE, ROW = 128, 128, 256
NOMINALS = (16384, 32768, 65536)


def load_signed_adaptive(source):
    # The existing CLI puts the reusable function before a pinned capture loop.
    code, separator, _ = source.read_text().partition("\nreceipt = json.loads(")
    assert separator
    argv = sys.argv
    try:
        sys.argv = [str(source), "", str(source.parent)]
        scope = {"__name__": "signed_adaptive_comparator"}
        exec(compile(code, str(source), "exec"), scope)
    finally:
        sys.argv = argv
    return scope["adaptive_read"]


def round_line(size):
    return -(-size // LINE) * LINE


def line_updates(before, after, append_only):
    changed = []
    for start in range(0, len(after), LINE):
        old_line = before[start:start + LINE]
        new_line = after[start:start + LINE]
        changed_line = (start + LINE > len(before) if append_only else
                        not old_line or old_line.ljust(LINE, b"\0") != new_line.ljust(LINE, b"\0"))
        if changed_line:
            changed.append(start)
    return len(changed) * LINE, sum(start < len(before) for start in changed) * LINE


def publication(seal_offset, pool, payloads, directories, prev_payloads, prev_directories, directory_types):
    bill = {}
    for layout, names in directory_types.items():
        changes = [line_updates(prev_directories[name], directories[name], name != "signed")
                   for name in names]
        resident = payloads[layout] + sum(round_line(len(directories[name])) for name in names)
        data_write = payloads[layout] - prev_payloads[layout]
        directory_write = sum(write for write, _ in changes)
        bill[layout] = dict(resident_K_B=resident, data_write_B=data_write,
                            directory_write_B=directory_write, fused_K_write_B=data_write + directory_write,
                            directory_old_read_B=sum(read for _, read in changes))
    return dict(offset=seal_offset, pool=pool, common_norm_write_B=LINE, layouts=bill)


def verify_and_load(split, root, history):
    case = root / "smollm3" / history
    archive, manifest, sha = split.screen.transfer.verify_case(root, "smollm3", history, LAYER)
    frozen_inputs = PANEL / "inputs.json"
    assert split.prior.digest(frozen_inputs) == manifest["frozen_inputs_sha256"]
    inputs = json.loads(frozen_inputs.read_bytes())
    family = next(d for d in inputs["cases"] if d["id"] == manifest["id"])
    for key in ("prefill_sha256_le_u32", "prefill_npy_sha256", "source_ids_sha256_le_u32"):
        assert family[key] == manifest[key]
    assert split.prior.digest(case / "token_ids.npy") == manifest["token_file_sha256"]
    ids = np.load(case / "token_ids.npy", allow_pickle=False)
    assert split.prior.sha(ids.astype("<u4").tobytes()) == manifest["token_ids_sha256_le_u32"]
    assert split.prior.sha(ids[:manifest["prefill_length"]].astype("<u4").tobytes()) == manifest["prefill_sha256_le_u32"]
    with np.load(archive, allow_pickle=False) as loaded:
        arrays = {name: loaded[name] for name in ("query_positions", "k", "q", "v")}
    for name in ("k", "q", "v"):
        assert split.prior.sha(arrays[name].astype("<u2").tobytes()) == manifest["operand_sha256_le_u16"][str(LAYER)][name]
    pos = arrays["query_positions"]
    assert pos.tolist() == manifest["query_positions"]
    assert np.array_equal(pos, np.arange(manifest["prefill_length"], manifest["final_visible"]))
    assert manifest["first_eos_offset"] is None and manifest["pre_eos_call_count"] == len(pos) == 384
    heads = manifest["query_heads"] // manifest["kv_heads"]
    q = split.prior.decode(arrays["q"][:, GROUP * heads:(GROUP + 1) * heads])
    k = arrays["k"][:, GROUP].copy()
    v = arrays["v"][:, GROUP].copy()
    return manifest, family, sha, split.prior.digest(case / "manifest.json"), pos, q, k, v


def replay_case(split, analytic, signed_adaptive, producer, args, workload, nominal):
    history = f"{workload}-{nominal}"
    manifest, family, source_sha, manifest_sha, pos, q, k, v = verify_and_load(split, args.raw, history)
    identity = ("smollm3", workload, nominal, LAYER, GROUP)
    pools = (pos + 1 - 64) // PAGE * PAGE
    unique_pools, first_offsets = np.unique(pools, return_index=True)
    assert first_offsets.tolist() == [0, 127, 255, 383]
    assert np.all(np.diff(unique_pools) == PAGE)
    key, value = split.prior.decode(k), split.prior.decode(v)
    abs_key = np.abs(key).max(1)
    value2 = np.einsum("ij,ij->i", value, value)
    atlas = analytic.signed_atlas(k[:pools[-1]])
    writer = split.SplitWriter(producer)
    directory_types = {"signed": ("signed",), "split": ("rank", "checkpoint")}
    previous_payloads = dict.fromkeys(directory_types, 0)
    previous_dirs = dict.fromkeys(("signed", "rank", "checkpoint"), b"")
    previous_signed_data = b""
    rows, phases = [], []
    for m, phase_offset in zip(unique_pools.tolist(), first_offsets.tolist(), strict=True):
        after = writer.advance(k, v, m)
        plan = split.prior.SignedPlan.encode(k[:m])
        layout = analytic.STAGES
        exponents = ((k[:m] >> 7) & 255).astype(np.uint8)
        widths = split.prior.exact_widths(exponents, layout, "row")
        cache = split.prior.SignedCache.encode(k[:m], widths, plan, layout, "row")
        assert cache.stream.startswith(previous_signed_data)
        dirs = dict(signed=cache.metadata, rank=np.asarray(writer.offsets, dtype="<u8").tobytes(),
                    checkpoint=bytes(writer.locators))
        payloads = dict(signed=len(cache.stream),
                        split=sum(map(len, (writer.base, writer.plane3, writer.fine, writer.rank))))
        phase = publication(phase_offset, m, payloads, dirs, previous_payloads, previous_dirs,
                            directory_types)
        phase["unfused_input_K_reread_B"] = (m - (phases[-1]["pool"] if phases else 0)) * ROW
        assert phase["layouts"]["split"]["resident_K_B"] == after["index_and_backing_B"]
        phases.append(phase)
        previous_payloads, previous_dirs, previous_signed_data = payloads, dirs, cache.stream
        for off in OFFSETS:
            if m != pools[off]:
                continue
            n = int(pos[off]) + 1
            seed = split.old.ref.seed_for((*identity, n - 1), 0)
            marks = split.old.ref.ClockForest(split.old.ref.dyadic_roots(m), seed).complete(m)
            marks_sha = split.prior.sha(marks.astype("<f8").tobytes())
            logits, lower, upper = analytic.matrix_dot(q[off], key[:n], abs_key[:n])
            stops, entries, weights = analytic.stopping(logits, marks, value[:n], value2[:n], m, writer.vmax)
            assert np.all(stops < analytic.END), (identity, off, stops)
            tail_B = (n - m) * ROW
            directory_B, raw_B, exp_sign_B, first_band_B = plan.fixed(0, m)
            assert directory_B == len(cache.metadata) and first_band_B == 0
            fixed = directory_B + raw_B + exp_sign_B + tail_B
            signed_K, pivot_K, line_counts, transcript = analytic.signed_prices(
                q[off], atlas, lower, upper, logits, marks, stops, plan.raw_pages, fixed)
            assert signed_K == fixed + LINE * sum(line_counts.values())
            assert transcript == split.prior.transcript(
                np.where(entries <= stops[:, None], entries, analytic.END),
                weights[:, :m] >= analytic.GRID[stops, None])
            compare = dict(total_K_B=signed_K, line_counts_by_next_stage=line_counts,
                           after_pivot_B=pivot_K, transcript=transcript)
            signed = signed_adaptive(cache, q[off], k[:n], v[:n], m, marks, compare)
            assert signed["stops"] == stops.tolist()
            row = dict(zip(("model", "workload", "nominal", "layer", "group", "position"),
                           (*identity, n - 1), strict=True))
            row.update(offset=off, m=m, n=n,
                       replicas=[dict(stops={"entry": {"levels": stops.tolist()}},
                                      shared_mark_sha256=marks_sha)])
            split_read = split.run_query(writer, q[off], k, v, row, {"signed_selective": compare})
            sampled = int((entries <= stops[:, None]).any(0).sum())
            assert split_read["sampled_rows"] == sampled
            common = dict(V_B=(sampled + n - m) * ROW, norm_read_B=LINE)
            assert common["V_B"] == split_read["common_V_B"] and LINE == split_read["common_norm_read_B"]
            split_terms = {name: split_read[name] for name in (
                "base_B", "directory_B", "checkpoint_directory_B", "third_B", "fine_B", "rank_B")}
            split_terms["tail_B"] = tail_B
            assert sum(split_terms.values()) == split_read["paid_K_B"]
            signed_terms = dict(directory_B=directory_B, raw_pages_B=raw_B, exp_sign_B=exp_sign_B,
                                tail_B=tail_B, mantissa_B={k: v * LINE for k, v in line_counts.items()})
            rows.append(dict(offset=off, visible=n, pool=m, tail=n - m, stops=stops.tolist(),
                             fallback=False, shared_mark_sha256=marks_sha, transcript=transcript,
                             common=common, signed=dict(query_K_B=signed_K, terms=signed_terms,
                                                       resident_K_B=len(cache.metadata) + len(cache.stream),
                                                       pivot_K_B=pivot_K, levels_checked=signed["levels_checked"]),
                             split=dict(query_K_B=split_read["paid_K_B"], terms=split_terms,
                                        pivot=split_read["pivot_bytes"], sampled_rows=sampled,
                                        work=split_read["work"])))
    common_write = dict(cold_raw_K_tail_B=int(pos[0] + 1 - pools[0]) * ROW,
                        cold_raw_V_B=int(pos[0] + 1) * ROW,
                        later_raw_KV_B=int(pos[-1] - pos[0]) * 2 * ROW,
                        norm_B=len(phases) * LINE)
    assert len(rows) == len(OFFSETS)
    return dict(case=manifest["id"], workload=workload, nominal=nominal, layer=LAYER, group=GROUP,
                prefill=manifest["prefill_length"], final_visible=manifest["final_visible"],
                model_revision=manifest["revision"], book=family.get("book_id"),
                ruler_seed=family.get("generator_seed"), frozen_inputs_sha256=manifest["frozen_inputs_sha256"],
                configured_max=manifest["config_max_position_embeddings"], archive_sha256=source_sha,
                manifest_sha256=manifest_sha, token_file_sha256=manifest["token_file_sha256"],
                common_write_B=common_write, publication=phases, rows=rows)


def main():
    if not __debug__:
        raise RuntimeError("Run this replay with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path, help="stage-A verified capture root's raw directory")
    parser.add_argument("output", type=Path)
    parser.add_argument("--workload", action="append", choices=("pg19", "ruler"))
    parser.add_argument("--nominal", action="append", type=int, choices=NOMINALS)
    args = parser.parse_args()
    assert np.__version__ == "2.5.5"
    sys.path.insert(0, str(SPLIT))
    import paid as split

    source = PILOTS / "native-buckets" / "signed_adaptive.py"
    analytic_source = PROGRESSIVE / "cadence.py"
    analytic = split.screen.transfer.load_cadence(analytic_source)
    signed_adaptive = load_signed_adaptive(source)
    producer_source = PROGRESSIVE / "row_reader.py"
    producer = split.old.load_producer(producer_source)
    sources = (Path(__file__), source, analytic_source, Path(split.__file__), producer_source,
               Path(split.old.__file__))
    pins = {path.name: split.prior.digest(path) for path in sources}
    cases = []
    for workload in args.workload or ("pg19", "ruler"):
        for nominal in args.nominal or NOMINALS:
            case = replay_case(split, analytic, signed_adaptive, producer, args, workload, nominal)
            cases.append(case)
            print(case["case"], [(r["offset"], r["signed"]["query_K_B"], r["split"]["query_K_B"])
                                for r in case["rows"]], flush=True)
    args.output.write_text(json.dumps(dict(source_sha256=pins, cases=cases), indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
