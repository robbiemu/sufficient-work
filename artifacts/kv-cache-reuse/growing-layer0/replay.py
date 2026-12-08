"""Reproduce layer-0 growth on both archived and freshly captured decoder histories."""

import argparse
import gzip
import json
from pathlib import Path
import platform
import zlib

import numpy as np

import complete_exact
import growth_store
from growth_store import LRU, PAGE, PAIR, SPILL, ScanState, Store, raw_tail, scan
from joint_v2 import attention, raw_tiles
from physical import DIM, GROUPS, LINE, align, digest, hash_path, rotate


BASELINE = "ca646452ef26f22fd6d5a2d1b9fb48aa347ff288"
TABLES = {"large": 16384, "capped": 4096}


def assert_pair(pair, key, value):
    np.testing.assert_array_equal(pair[:, 0], key)
    np.testing.assert_array_equal(pair[:, 1], value)


def subtract(later, earlier):
    return {k: val - earlier.get(k, 0) for k, val in sorted(later.items())}


def writer_total(counts):
    return counts["read_bytes"] + counts["written_bytes"]


class AuditedStore:
    def __init__(self, slots):
        self.store = Store(slots)
        self.readers = {"cold": ScanState(), "bounded": ScanState(LRU)}
        self.reference = {}
        self.first_spill = None

    def check_seal(self, tokens, pre, post, value, refs):
        store = self.store
        position = store.pool - PAGE
        sealed = slice(position, store.pool)
        first = len(self.reference)
        for i, ref in enumerate(refs, position):
            identity = (int(tokens[i]), pre[i].tobytes(), value[i].tobytes())
            if identity not in self.reference and len(self.reference) < store.slots // 2:
                self.reference[identity] = len(self.reference)
            expected = self.reference.get(identity, SPILL)
            assert ref == expected
            if ref == SPILL and self.first_spill is None:
                self.first_spill = i
        for reader in self.readers.values():
            page = reader.page(position, store.ids, store.bank, store.spill)
            assert_pair(page, post[sealed], value[sealed])
        assert len(self.reference) == store.classes
        assert all(state.spilled * PAIR == len(store.spill) for state in self.readers.values())
        return dict(new_prototypes=store.classes-first, new_spill_rows=refs.count(SPILL),
                    previous_prototype_hits=sum(ref < first for ref in refs))

    def costs(self):
        store = self.store
        common = LINE + len(store.ids) + (store.n - store.pool) * PAIR
        spill_movement = len(store.spill)
        totals = {}
        for mode, state in self.readers.items():
            loads = store.classes if mode == "cold" else state.misses
            totals[mode] = common + spill_movement + loads * PAIR
        return dict(external_scan_bytes=totals, writer=store.writer_bytes(),
                    raw_spill_rows=spill_movement // PAIR, spill_query_bytes=spill_movement,
                    cold_prototype_loads=store.classes, bounded_prototype_loads=self.readers["bounded"].misses,
                    raw_tail_bytes=(store.n - store.pool) * PAIR)

    def check_published(self, post, value, query=None):
        store = self.store
        assert store.n == store.published
        outputs = {}
        for name, state in self.readers.items():
            pair, loads = scan(store.header, store.ids, store.bank, store.spill, store.raw, state.capacity)
            assert_pair(pair, post[:store.n], value[:store.n])
            assert loads == (store.classes if name == "cold" else state.misses)
            outputs[name] = dict(key=digest(pair[:, 0]), value=digest(pair[:, 1]), checked_words=pair.size)
            if query is not None:
                oracle = attention(query, raw_tiles(post, value, store.n))
                replay = attention(query, raw_tiles(pair[:, 0], pair[:, 1], store.n))
                assert replay.tobytes() == oracle.tobytes()
                outputs[name]["chronological_attention_sha256_le_f64"] = digest(replay)
        return outputs


def native_examples(store, tokens, pre, post, value, prefill):
    first = {}
    out = {}
    refs = np.frombuffer(store.ids, dtype="<u2")
    for i, ref in enumerate(map(int, refs)):
        if ref == SPILL:
            continue
        token = int(tokens[i])
        j = first.setdefault(token, i)
        if j == i:
            continue
        first_ref = int(refs[j])
        phase = "decode" if i >= prefill else "prefill"
        if ref == first_ref and f"{phase}_reuse" not in out:
            assert pre[i].tobytes() == pre[j].tobytes() and value[i].tobytes() == value[j].tobytes()
            changed = np.argwhere(post[i] != post[j])
            if len(changed):
                g, d = map(int, changed[0])
                out[f"{phase}_reuse"] = dict(positions=[j, i], token=token, class_id=ref,
                                             kv_head=g, coordinate=d, shared_pre_key_word=int(pre[i, g, d]),
                                             shared_value_word=int(value[i, g, d]),
                                             post_key_words=[int(post[j, g, d]), int(post[i, g, d])])
        if ref != first_ref and f"{phase}_variant" not in out:
            same_key = pre[i].tobytes() == pre[j].tobytes()
            words = value if same_key else pre
            g, d = map(int, np.argwhere(words[i] != words[j])[0])
            out[f"{phase}_variant"] = dict(positions=[j, i], token=token, class_ids=[first_ref, ref],
                                            kv_head=g, coordinate=d, operand="value" if same_key else "pre_key",
                                            words=[int(words[j, g, d]), int(words[i, g, d])])
        if len(out) == 4:
            break
    return out


def percentiles(samples):
    data = sorted(samples)
    return {f"p{p}": data[(p * len(data) - 1) // 100] for p in (50, 95, 100)}


def replay(tokens, pre, post, value, schedule, prefill, queries):
    arms = {name: AuditedStore(size) for name, size in TABLES.items()}
    comparator = complete_exact.Comparators()
    snapshots, decode = [], []
    writer_prefill = {}
    comparators_prefill = {}
    endpoints = {}
    seen = 0
    for start, stop, phase in schedule:
        assert start == seen < stop <= len(tokens)
        assert (phase == "prefill" and stop <= prefill) or (phase == "decode" and start >= prefill and stop == start + 1)
        for n in range(start, stop):
            changes = {}
            for name, arm in arms.items():
                refs = arm.store.append(int(tokens[n]), pre[n], post[n], value[n])
                if refs is not None:
                    changes[name] = arm.check_seal(tokens, pre, post, value, refs)
            if changes:
                assert changes.keys() == arms.keys()
                pool = arms["large"].store.pool
                sealed = slice(pool - PAGE, pool)
                comparator.seal(tokens[sealed], pre[sealed], post[sealed], value[sealed])
                for name, arm in arms.items():
                    tail = slice(pool, n + 1)
                    assert_pair(raw_tail(arm.store.raw, pool, n + 1), post[tail], value[tail])
                    changes[name].update(arm.costs())
                snapshots.append(dict(visible_rows=n+1, sealed_rows=pool, phase=phase,
                                      dictionary=changes, exact=comparator.costs(n+1)))
        seen = stop
        for arm in arms.values():
            arm.store.publish()
            tail = slice(arm.store.pool, stop)
            assert_pair(raw_tail(arm.store.raw, arm.store.pool, stop), post[tail], value[tail])
        if stop == prefill:
            writer_prefill = {name: arm.store.writer_bytes() for name, arm in arms.items()}
            comparators_prefill = comparator.costs(stop)
        if phase != "decode":
            continue
        exact_costs = comparator.costs(stop)
        exact_reads = {name: val["external_read_bytes"] for name, val in exact_costs.items()}
        decode.append(dict(position=stop-1, dense_bytes=stop*PAIR,
                           dictionary={name: arm.costs() for name, arm in arms.items()}, exact_bytes=exact_reads))
        if stop in (prefill + 1, len(tokens)) or (snapshots and snapshots[-1]["visible_rows"] == stop):
            endpoints[str(stop)] = {name: arm.check_published(post, value, queries.get(stop-1))
                                    for name, arm in arms.items()}
    assert seen == len(tokens) and writer_prefill and decode
    exact_final = comparator.costs(seen)
    exact_totals = {}
    for name, cost in exact_final.items():
        reads = sum(row["exact_bytes"][name] for row in decode)
        construction = comparators_prefill[name]
        exact_totals[name] = dict(decode_reads=reads, prefill_writer_bytes=construction["writer_read_bytes"]
                                  + construction["writer_written_bytes"],
                                  append_writer_read_bytes=cost["writer_read_bytes"]-construction["writer_read_bytes"],
                                  append_writer_written_bytes=cost["writer_written_bytes"]-construction["writer_written_bytes"],
                                  lifetime_bytes=reads + cost["writer_read_bytes"] + cost["writer_written_bytes"])
    floor = (seen - prefill) * PAIR + sum(min(row["exact_bytes"].values()) for row in decode)
    strongest = min(exact_totals, key=lambda name: exact_totals[name]["lifetime_bytes"])
    totals = {}
    for name, arm in arms.items():
        store = arm.store
        writer = store.writer_bytes()
        stage = writer_prefill[name]
        scan_sums = {mode: sum(row["dictionary"][name]["external_scan_bytes"][mode] for row in decode)
                     for mode in arm.readers}
        ratio = {mode: (read + writer_total(writer)) / exact_totals[strongest]["lifetime_bytes"]
                 for mode, read in scan_sums.items()}
        ratio_floor = {mode: (read + writer_total(writer)) / floor for mode, read in scan_sums.items()}
        diffs = {mode: percentiles(row["dictionary"][name]["external_scan_bytes"][mode]
                                  - min(row["exact_bytes"].values()) for row in decode) for mode in arm.readers}
        totals[name] = dict(classes=store.classes, first_spill_position=arm.first_spill,
                            prefill_writer=stage, append_writer=subtract(writer, stage),
                            full_writer_counts=dict(store.work), total_writer=writer, storage=store.storage(),
                            decode_reads=scan_sums, lifetime_bytes={mode: read+writer_total(writer)
                                                                  for mode, read in scan_sums.items()},
                            ratio_of_best_fixed_exact_lifetime=ratio, ratio_of_optimistic_exact_lifetime_floor=ratio_floor,
                            warm_delta_from_best_exact_bytes=diffs, final_scan=arm.costs())
    large = arms["large"].store
    assert large.pool > 0
    warm_winners = sorted({min(row["exact_bytes"], key=row["exact_bytes"].get) for row in decode})
    return dict(prefill_rows=prefill, decode_calls=len(decode), final_rows=seen,
                prefill_seals=sum(x["phase"] == "prefill" for x in snapshots),
                decode_seals=sum(x["phase"] == "decode" for x in snapshots), seals=snapshots, calls=decode,
                full_reader_checks=endpoints, final_exact_comparators=exact_final, totals=totals,
                dense_lifetime_bytes=seen*PAIR + sum(row["dense_bytes"] for row in decode),
                best_fixed_exact=strongest, best_warm_exact_layouts=warm_winners, exact_totals=exact_totals,
                optimistic_exact_lifetime_floor_bytes=floor,
                cold_initialized_writer_bytes={name: arm.store.slots * growth_store.SLOT.size
                                               for name, arm in arms.items()},
                native_examples=native_examples(large, tokens, pre, post, value, prefill),
                sealed_rope_arithmetic_per_dictionary_row=dict(f32_phase_multiplications=64, f32_sines=64,
                                                              f32_cosines=64, bf16_products=512, bf16_adds=256))


def fixture():
    rng = np.random.default_rng(15)
    ids = np.arange(896) % (LRU + 1)
    key = rng.integers(0x3e00, 0x3f80, (LRU+1, GROUPS, DIM), dtype="<u2")[ids]
    value = rng.integers(0x3d00, 0x3f50, (LRU+1, GROUPS, DIM), dtype="<u2")[ids]
    native = rotate(key, np.arange(len(key)))
    replayed = replay(ids, key, native, value, [(0,895,"prefill"),(895,896,"decode")], 895, {})
    result = replayed["totals"]["large"]
    final = result["final_scan"]
    assert final["bounded_prototype_loads"] == 768
    assert final["external_scan_bytes"]["bounded"] == 896 * PAIR + 128 + 2 * 768
    # The first two rows differ only in value's zero sign. The next new class
    # spills, a later known row hits, and the spilled class can spill again.
    pattern = np.arange(192) % 6
    tokens = np.array([0, 0, 1, 0, 1, 0], dtype="<u4")[pattern]
    tiny_pre = np.full((len(tokens), GROUPS, DIM), 0x3f80, dtype="<u2")
    tiny_values = tiny_pre.copy()
    tiny_values[np.isin(pattern, [1, 5]), 0, 0] = 0x8000
    tiny_values[np.isin(pattern, [0, 3]), 0, 0] = 0
    tiny_post = rotate(tiny_pre, np.arange(len(tokens)))
    tiny = AuditedStore(4)
    for i in range(len(tokens)):
        refs = tiny.store.append(int(tokens[i]), tiny_pre[i], tiny_post[i], tiny_values[i])
        if refs is not None:
            tiny.check_seal(tokens, tiny_pre, tiny_post, tiny_values, refs)
            assert refs[:6] == [0, 1, SPILL, 0, SPILL, 1]
    tiny.store.publish()
    return dict(cyclic_257=dict(rows=len(ids), calls=replayed["calls"], totals=replayed["totals"],
                                full_reader_checks=replayed["full_reader_checks"]),
                tiny_overflow=dict(first_six_class_ids=refs[:6], first_spill=tiny.first_spill,
                                   reader_checks=tiny.check_published(tiny_post, tiny_values),
                                   writer_counts=dict(tiny.store.work), **tiny.costs()))


def archive_job(root, projections, pin):
    name = pin["id"]
    source = root / name
    token_path = source / "token_ids.npy"
    native = source / "layer_00.npz"
    projection = projections / f"{name}-pre-rope.npz"
    tokens = np.load(token_path, allow_pickle=False)
    with np.load(native, allow_pickle=False) as archive:
        post, value, query = (archive[x] for x in ("k", "v", "q"))
        assert archive["query_positions"].tolist() == pin["query_positions"]
    with np.load(projection, allow_pickle=False) as replay:
        pre = replay["key"]
        np.testing.assert_array_equal(replay["value"], value)
    prefill = pin["prefill_length"]
    assert pin["generated_ids"] == tokens[prefill:].tolist()
    assert digest(tokens[:prefill]) == pin["prefill_sha256_le_u32"]
    assert digest(tokens) == pin["token_ids_sha256_le_u32"]
    hashes = {path.name: hash_path(path) for path in (token_path, native, projection)}
    assert hashes[native.name] == pin["layer_file_sha256"][native.name]
    for name, data in (("k", post), ("v", value), ("q", query)):
        assert digest(data) == pin["operand_sha256_le_u16"]["0"][name]
    schedule = [(0, prefill, "prefill"), *((i, i+1, "decode") for i in range(prefill, len(tokens)))]
    return tokens, pre, post, value, schedule, prefill, dict(zip(pin["query_positions"], query)), hashes


def fresh_job(root, job):
    source = root / job["id"]
    token_path = source / "token_ids.npy"
    native = source / "layer_00.npz"
    tokens = np.load(token_path, allow_pickle=False)
    with np.load(native, allow_pickle=False) as archive:
        pre, post, value = (archive[x] for x in ("key_pre", "key", "value"))
    prefill = job["prefill_rows"]
    assert digest(tokens[:prefill]) == job["prefill_sha256_le_u32"]
    assert digest(tokens) == job["tokens_sha256_le_u32"]
    assert tokens[prefill:].tolist() == job["generated"]
    for name, data in (("key_pre", pre), ("key", post), ("value", value)):
        assert digest(data) == job["operand_sha256_le_u16"]["0"][name]
    return tokens, pre, post, value, job["schedule"], prefill, {}, {
        path.name: hash_path(path) for path in (token_path, native)}


def result(job):
    tokens, pre, post, value, schedule, prefill, queries, hashes = job
    assert tokens.dtype == np.dtype("<u4")
    for words in (pre, post, value):
        assert words.dtype == np.dtype("<u2") and words.shape == (len(tokens), GROUPS, DIM)
        assert not np.any((words & 0x7f80) == 0x7f80)
    np.testing.assert_array_equal(rotate(pre, np.arange(len(tokens))), post)
    return dict(input_file_sha256=hashes, operand_sha256_le_u16=dict(pre=digest(pre), post=digest(post), value=digest(value)),
                token_sha256_le_u32=digest(tokens), **replay(tokens, pre, post, value, schedule, prefill, queries))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "projections", "fresh", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--holdout", type=Path)
    parser.add_argument("--only", action="append")
    args = parser.parse_args()
    packet = Path("artifacts/kv-cache-reuse")
    archive_source = packet / "greedy-manifest.json"
    new_source = args.fresh / "native.json"
    archive = json.loads(archive_source.read_text())
    fresh = json.loads(new_source.read_text())
    held_source = args.holdout / "native.json" if args.holdout else None
    holdout = json.loads(held_source.read_text()) if held_source else None
    sources = ("plan.md", "growth_store.py", "complete_exact.py", "replay.py")
    base_files = [packet / name for name in ("generalization/append.py", "generalization/exact_formats.py",
                                            "generalization/capture.py", "layer0/generate.py", "layer0/joint_v2.py",
                                            "layer0/physical.py", "greedy-manifest.json")]
    base_files += [Path("artifacts/kv-key-discovery/check_mass_formats.py"),
                   Path("scripts/replay_kv_progressive_key_mass.py"),
                   Path("scripts/capture_kv_decoder_traces.py"), Path("scripts/prepare_kv_decoder_prompts.py"),
                   Path("artifacts/rekv-engineering/panel/pins/middle-manifest.json")]
    here = Path(__file__).resolve().parent
    hashes = {name: hash_path(here / name) for name in sources}
    input_hashes = {str(path): hash_path(path) for path in base_files}
    input_hashes.update(fresh_native_manifest=hash_path(new_source),
                        archived_projection_verification=hash_path(args.projections / "projection-results.json"))
    if held_source:
        input_hashes.update(holdout_native_manifest=hash_path(held_source))
    evidence = dict(baseline_revision=BASELINE, source_sha256=hashes, base_file_sha256=input_hashes,
                    native_capture={"fresh_development": fresh, "holdout": holdout},
                    python=platform.python_version(), numpy=np.__version__,
                    zlib=zlib.ZLIB_RUNTIME_VERSION, results={}, boundary_fixtures=fixture())
    jobs = [(f"archive:{pin['id']}", archive_job, (args.archive, args.projections, pin))
            for pin in archive["prompts"]]
    jobs.extend((f"fresh:{pin['id']}", fresh_job, (args.fresh, pin)) for pin in fresh["prompts"])
    if holdout:
        jobs.extend((f"holdout:{pin['id']}", fresh_job, (args.holdout, pin)) for pin in holdout["prompts"])
    for name, prepare, arguments in jobs:
        if args.only is not None and name not in args.only:
            continue
        print(name, flush=True)
        evidence["results"][name] = result(prepare(*arguments))
        print(name, evidence["results"][name]["totals"]["large"]["ratio_of_best_fixed_exact_lifetime"], flush=True)
    assert evidence["results"]
    data = json.dumps(evidence, sort_keys=True, separators=(",", ":")) + "\n"
    args.output.write_bytes(gzip.compress(data.encode(), mtime=0))


if __name__ == "__main__":
    main()
