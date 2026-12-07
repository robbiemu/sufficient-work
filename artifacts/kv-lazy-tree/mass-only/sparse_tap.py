"""Chronological sparse update of the common weighted-clock rate profile."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from profile_replay import (LEAF, SIGNED_METHOD, constraints, decode, dyadic_roots, index,
                            rank, read_json, replay_profile, sha)


def lines(mask, records_per_line):
    return set((np.flatnonzero(mask) // records_per_line).tolist())


def appended(first, stop, records_per_line):
    if first >= stop:
        return set()
    return set(range(first // records_per_line, (stop - 1) // records_per_line + 1))


def grow_cost(before, pool, widths):
    # Per-level aligned contiguous arrays; a partial last line is read before
    # appending more records. Existing child summaries feed a new parent once.
    persist_read, persist_write = set(), set()
    for width, count_per_line in [(1, 32)] + [(w, 8) for w in widths]:
        old, new = before // width, pool // width
        if old == new:
            continue
        persist_write.update((width, k) for k in appended(old, new, count_per_line))
        if old % count_per_line:
            persist_read.add((width, old // count_per_line))
        if width > LEAF and 2*old < before // (width // 2):
            persist_read.add((width // 2, 2*old // 8))
    return 128 * len(persist_read), 128 * len(persist_write)


def summaries(profile, width):
    n = len(profile) // width * width
    x = profile[:n].reshape(-1, width)
    return x.sum(axis=1, dtype=np.uint64), x.max(axis=1)


def replay(repo, captures):
    art = repo / "artifacts"
    manifest_path = art / "rekv-engineering/panel/pins/manifest.json"
    signed_path = art / "kv-key-discovery/signed-panel.json.gz"
    stop_path = art / "kv-bridge/stops_first_entry.json.gz"
    manifest = read_json(manifest_path)
    signed, stops = read_json(signed_path), read_json(stop_path)
    assert sha(manifest_path) == signed["sha256"]["manifest"] == stops["manifest_sha256"]
    signed, stops = index(signed["rows"]), index(stops["rows"])
    assert signed.keys() == stops.keys() and len(signed) == 256
    out = []
    for pidx, prompt in enumerate(manifest["prompts"]):
        for name, expected in prompt["layer_file_sha256"].items():
            source = captures / prompt["id"] / name
            assert sha(source) == expected
            layer = int(source.stem.split("_")[1])
            with np.load(source) as f:
                queries, keys = decode(f["q"]), f["k"]
                assert f["query_positions"].tolist() == prompt["query_positions"]
            for group in range(2):
                profile = np.array([], dtype="<u4")
                k = decode(keys[:, group])
                for offset in manifest["primary_offsets"]:
                    pos = prompt["query_positions"][offset]
                    ident = prompt["id"], layer, group, pos
                    ref = signed[ident]
                    frozen = stops[ident]["methods"]["first_entry"]
                    n, pool = ref["n"], ref["pool"]
                    assert n == pos + 1 and pool == (n - 64) // 128 * 128
                    cold = len(profile) == 0
                    old_pool = len(profile)
                    assert pool >= old_pool
                    if pool > old_pool:
                        profile = np.r_[profile, np.full(pool-old_pool, 256, dtype="<u4")]
                    q = queries[offset, group*6:(group+1)*6]
                    logits = q @ k[:n].T / math.sqrt(k.shape[1])
                    w = np.exp(logits - logits.max(axis=1, keepdims=True))
                    tau = np.exp2(-np.array(frozen["levels"]) / 4)
                    assert frozen["levels"] == ref["levels"] and not frozen["fallback"]
                    seed = np.random.SeedSequence([7, pidx, layer, group, pos])
                    marks = 1 - np.random.Generator(np.random.PCG64(seed)).random(pool)
                    hits = w[:, :pool] >= tau[:, None] * marks
                    union = hits.any(axis=0)
                    assert hashlib.sha256(union.tobytes()).hexdigest() == ref["exact_sample_sha256"]
                    assert union.sum() == frozen["sampled_rows"] == ref["samples"]
                    levels = constraints(w[:, :pool])
                    signed_bytes = ref["methods"][SIGNED_METHOD]["paid_key_bytes"]
                    account, exact, opened, visited = replay_profile(
                        w[:, :pool], w[:, pool:].max(axis=1), tau, marks, union,
                        signed_bytes, n, profile.astype("f8"), levels, dyadic_roots(pool), True)
                    # Only the true first-entry sample, exact window and local
                    # exact K reads enter the persisted refresh. All live ratio
                    # caps in the search above continue to be granted.
                    denom = w[:, pool:].sum(axis=1)
                    for h in range(len(w)):
                        assert np.all(~hits[h] | exact)
                        denom[h] += np.maximum(w[h, :pool][hits[h]], tau[h]).sum()
                    assert np.all(denom >= 1)
                    next_profile = profile.copy()
                    update = np.maximum(1, np.rint(256*n*(w[:, :pool][:, exact] / denom[:, None]).max(axis=0)))
                    assert update.max(initial=1) < 2**32
                    next_profile[exact] = update.astype("<u4")
                    changed = next_profile != profile
                    assert np.all(~changed | exact)
                    if cold:
                        # The cold query uses implicit ones. Its resulting
                        # entire backing is published for following calls.
                        qr = hr = ar = aw = 0
                        rw = 128 * ((pool+31)//32)
                        hw = 128 * sum((pool//m+7)//8 for m in levels)
                    else:
                        ar, aw = grow_cost(old_pool, pool, levels)
                        qr = 128 * len(lines(opened, 32))
                        hr = 128 * sum(len(lines(x,8)) for x in visited.values())
                        rw = 128 * len(lines(changed, 32))
                        hw = 0
                        for m in levels:
                            oldsum, oldmax = summaries(profile, m)
                            newsum, newmax = summaries(next_profile, m)
                            dirty = (oldsum != newsum) | (oldmax != newmax)
                            assert np.all(~dirty | visited[m])
                            hw += 128 * len(lines(dirty, 8))
                        # All partial-line update reads were funded by query.
                        assert lines(changed, 32) <= lines(opened, 32)
                    state = dict(append_read=ar, append_write=aw, rate_read=qr, header_read=hr,
                                 rate_write=rw, header_write=hw)
                    margin = signed_bytes - account["selective_key_bytes"]
                    out.append(dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer,
                        group=group, position=pos, offset=offset, n=n, pool=pool, old_pool=old_pool,
                        samples=int(union.sum()), exact_rows=int(exact.sum()), changed_rows=int(changed.sum()),
                        state=state, signed_bytes=signed_bytes, free_caps=account,
                        write_margin_per_pool=(margin - rw - hw - aw) / pool,
                        state_margin_per_pool=(margin - sum(state.values())) / pool))
                    profile = next_profile
            print(prompt["id"], layer, flush=True)
    assert len(out) == 256
    return dict(sha256={p.name: sha(p) for p in [manifest_path, signed_path, stop_path]},
                source=sha(Path(__file__)), helper=sha(Path(__file__).with_name("profile_replay.py")),
                numpy=np.__version__, rows=out)


def summarize(rows):
    out = {}
    for wl in sorted({r["workload"] for r in rows}):
        allrows = [r for r in rows if r["workload"] == wl]
        out[wl] = {}
        for label, rs in [("all", allrows), ("warm",[r for r in allrows if r["offset"] > 0])]:
            raw = [r["free_caps"]["selective_margin_per_pool"] for r in rs]
            writes = [r["write_margin_per_pool"] for r in rs]
            state = [r["state_margin_per_pool"] for r in rs]
            out[wl][label] = dict(count=len(rs),
                raw_p05=rank(raw,.05), raw_wins=sum(x>0 for x in raw),
                write_p05=rank(writes,.05), write_wins=sum(x>0 for x in writes),
                state_p05=rank(state,.05), state_wins=sum(x>0 for x in state),
                state_p95_bytes_per_pool=rank([sum(r["state"].values())/r["pool"] for r in rs],.95),
                key_ratio_p95=rank([(r["free_caps"]["selective_key_bytes"]+
                        sum(r["state"].values()))/(256*r["n"]) for r in rs],.95))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("repo", type=Path)
    p.add_argument("captures", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    result = replay(args.repo, args.captures)
    result["summary"] = summarize(result["rows"])
    args.out.write_text(json.dumps(result, sort_keys=True))
    print(json.dumps(result["summary"], indent=1))
