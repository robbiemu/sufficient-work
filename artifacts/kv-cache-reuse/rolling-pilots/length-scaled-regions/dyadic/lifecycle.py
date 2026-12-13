"""Walk every requested decoder position with carried index and split writers."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from calibrate import BANK, LENGTHS, OFFSETS, PHASES
from dyadic_index import Writer
from inputs import checksum, digest, history, save
from replay_paid import evaluate
from split_control import SplitState


def nested(folder):
    archive = folder / "nested.npz"
    info = json.loads((folder / "nested.json").read_bytes())
    assert checksum(archive) == info["archive_sha256"]
    with np.load(archive, allow_pickle=False) as f:
        q, k, v, ids = (f[name] for name in ("q", "k", "v", "tokens"))
    assert q.shape == (3, 384, 4, 128) and k.shape == v.shape == (65472, 128)
    assert ids.shape == (65472,) and ids.dtype == np.dtype("<u4")
    for name, x in zip(("q", "k", "v", "tokens"), (q, k, v, ids)):
        assert digest(x) == info["array_sha256"][name]
    for x in (q, k, v):
        assert x.dtype == np.dtype("<u2") and ((x & 0x7f80) != 0x7f80).all()
    windows, text, last = [], [], 0
    for h, (n, window) in enumerate(zip(LENGTHS, info["windows"], strict=True)):
        start, stop = n-448, n-64
        assert (window["query_begin"], window["visible"]) == (start, stop)
        assert digest(k[:stop]) == window["k_sha256"] and digest(v[:stop]) == window["v_sha256"]
        assert digest(q[h]) == window["q_sha256"]
        assert ids[start:stop].tolist() == window["generated_ids"]
        text.append(ids[last:start])
        last = stop
        windows.append((n, q[h], np.arange(start, stop)))
    assert digest(np.concatenate(text)) == info["stream_sha256"]
    return k, v, windows, info["archive_sha256"]


def trajectory(raw, case):
    if case == "nested":
        return nested(raw)
    q, k, v, pos = history(raw, case)
    return k, v, [(int(case.rsplit("-", 1)[1]), q, pos)], checksum(raw/case/"layer_17.npz")


def grow(writer, k, v, n):
    """Pay every intervening 128-row seal, including between nested windows."""
    while writer.n < n:
        next_seal = ((writer.n - 64)//128 + 1)*128 + 64
        stop = min(next_seal, n) if writer.n else n
        writer.append(k[writer.n:stop], v[writer.n:stop])


def split_publication(split):
    a, rows = split["append"], split["publication"]
    raw_k = a["cold_raw_K_tail_write_B"] + a["subsequent_raw_K_append_B"]
    raw_v = a["cold_raw_V_write_B"] + a["subsequent_raw_V_append_B"]
    old = sum(x["directory_old_read_B"] for x in rows)
    writes = sum(x["fused_K_write_B"] for x in rows)
    # Both writers retain a single norm line and pay its read at every update.
    norm = sum(x["common_norm_write_B"] for x in rows) + 128 * max(0, len(rows)-1)
    fused = raw_k + raw_v + old + writes + norm
    return dict(raw_K_append_B=raw_k, raw_V_append_B=raw_v, directory_read_B=old, codec_write_B=writes,
                common_norm_B=norm, fused_B=fused, unfused_B=fused + 2*split["pool"]*256,
                sealed_resident_B=rows[-1]["resident_K_B"], seals=len(rows))


def concise(record, nominal):
    log, control, split = record["reader"], record["population"], record["split"]
    t, gap = log["traffic"], log["random"]
    base = t["K_terms_B"]
    k3 = log["k3"]
    full_scan = 256 * log["visible"]
    seq = [(level["level"], note["head"], note["hit_sha256"], note["heavy_sha256"])
           for level in log["attempts"] for note in level["checks"]]
    transcript = sha256(json.dumps([seq, t["address_sha256"], split["sparse"]["line_ids_sha256"]],
                                   sort_keys=True).encode()).hexdigest()
    return dict(nominal=nominal, offset=record["offset"], visible=log["visible"], pool=log["pool"],
                phase=log["phase"], issued=int(log["issued"]), reason=log["dense_reason"] or "",
                levels="/".join(str(x) if x is not None else "-" for x in log["stops"]),
                K_B=t["K_B"], V_B=t["V_B"], norm_B=t["norm_B"], joint_B=t["joint_B"],
                split_K_B=split["K_B"], split_V_B=split["V_B"], split_joint_B=split["joint_B"],
                split_norm_B=split["norm_B"], raw_K_B=base["raw_keys"], prefix_1_B=base["prefix_1"],
                prefix_2_B=base["prefix_2"], coarse_B=t["K_B"]-base["raw_keys"]-base["prefix_1"]-base["prefix_2"],
                dense_K_B=full_scan, missed_mass_bound=max(k3["upper"]),
                missed_mass_observed=max(control["unread_key_mass"]), k3_passed=int(k3["passed"]),
                K3_completion_K_B=t["K_B"]+(0 if k3["passed"] else full_scan-base["raw_keys"]),
                regions=log["regions"], skipped=log["regions_without_prefix"], proposals=gap["proposals"],
                random_bits=gap["random_bits"], with_source_B=log["joint_plus_source_B"],
                guard=max(log["rms_upper"]), error=max(control["realized_rms_upper"]),
                reached=control["reached_head_levels"], output_sha256=log["output_sha256"],
                mark_sha256=control["complete_mark_sha256"], transcript_sha256=transcript)


def walk(raw, case, out, mpfr, start=0, end=None, scheduled=False, compare=None):
    k, v, windows, source = trajectory(raw, case)
    targets = tuple(int(pos[i]) for _, _, pos in windows for i in OFFSETS)
    assert case != "nested" or targets == PHASES
    assert checksum(BANK) == json.loads(BANK.with_name("calibration.json").read_bytes())["bank_sha256"]
    writer = Writer(len(k), BANK.read_bytes(), targets)
    state = SplitState()
    end = 384 * len(windows) if end is None else end
    assert 0 <= start < end <= 384 * len(windows)
    if scheduled:
        selected = [j for j in range(start, end) if j % 384 in OFFSETS]
        if not selected:
            raise ValueError("the requested slice contains no scheduled checks")
        end = selected[-1]+1
    cold = int(windows[0][-1][0]) + 1
    out.mkdir(exist_ok=True, parents=True)
    file = out / f"{case}-{start}-{end}.jsonl"
    print("begin", case, start, end, source, flush=True)
    with file.open("w") as stream:
        for i, (nominal, qs, positions) in enumerate(windows):
            for offset, q in enumerate(qs):
                cursor = 384*i + offset
                if cursor >= end:
                    break
                n = int(positions[offset]) + 1
                grow(writer, k, v, n)
                if cursor < start or (scheduled and offset not in OFFSETS):
                    continue
                record = evaluate(writer, q, cold, mpfr, case, offset, state=state, quiet=True)
                short = concise(record, nominal)
                if offset in OFFSETS:
                    record.update(layer_sha256=source, bank_sha256=checksum(BANK))
                    if compare is not None and case != "nested":
                        saved = json.loads((compare / f"{case}-{offset}.json").read_bytes())
                        assert record == saved, (case, offset, "checkpoint differs")
                    if case == "nested" and scheduled:
                        save(out / f"nested-{nominal}-{offset}.json", record)
                if cursor % 32 == 0 or offset == 383 or not short["issued"]:
                    print("checked", case, nominal, offset, short["issued"], short["joint_B"],
                          short["split_joint_B"], short["guard"], flush=True)
                stream.write(json.dumps(short, sort_keys=True, allow_nan=False) + "\n")
                stream.flush()
    cost = writer.lifecycle()
    # Full per-seal details stay in the writer receipt for each independent
    # history. Compact long nested receipts by aggregating the transition.
    cost["old_node_merge_B"] = sum(s["old_node_read_B"] for s in cost["seals"] if s["combine"])
    cost["merged_at"] = [s["pool"] for s in cost["seals"] if s["combine"]]
    cost["reindexed_at"] = [s["pool"] for s in cost["seals"] if s["rebuild"]]
    cost["seals"] = len(cost["seals"])
    assert writer.n == short["visible"]
    meta = dict(case=case, start=start, end=end, scheduled=scheduled, source=source,
                bank=checksum(BANK), dyadic=cost, split=split_publication(record["split"]))
    save(file.with_suffix(".json"), meta)
    print("complete", file, checksum(file), flush=True)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--case", required=True)
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--end", type=int)
    p.add_argument("--scheduled", action="store_true")
    p.add_argument("--compare", type=Path, help="require exact prior scheduled receipts")
    p.add_argument("--mpfr", type=Path, required=True)
    args = p.parse_args()
    walk(args.raw, args.case, args.out, args.mpfr, args.start, args.end, args.scheduled, args.compare)
