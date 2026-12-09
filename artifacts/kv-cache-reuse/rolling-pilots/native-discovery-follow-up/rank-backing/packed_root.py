"""Replay the original Fourier caps and Li decisions from rank-partitioned exact K."""
from argparse import ArgumentParser
from hashlib import file_digest as digest_file
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np


LINE = 128
WIDTH = 128
PAGE = 128
NATIVE_ROW_BYTES = 2 * WIDTH
PACKED_BACKING_PIN = "fb87ed74095c5846ec2f94abef9fd2540a2c468a8f27f6b3b65a5ce41eb12e5b"
TRAIN_PIN = "82b2999e4d8a90a185d43b64b00a66ec1f066a25eb498e7dd5f0ffb5b7df076f"
FIELDS = ("shared", "cold_only", "last_only", "complement")
OFFSETS = (0, 127, 255, 383)


def aligned_size(n, granule):
    return (n + granule - 1) // granule * granule


def file_digest(path):
    with path.open("rb") as stream:
        return digest_file(stream, "sha256").hexdigest()


def padded_words(words):
    padded = np.zeros((aligned_size(len(words), PAGE), WIDTH), dtype="<u2")
    padded[:len(words)] = words
    return padded


def transferred(writes):
    return sum(value for name, value in writes.items() if name.endswith(("_write_B", "_reread_B")))


class PublishedKeys:
    def __init__(self, codec, factory, cold, r0, r1):
        self.cold = len(cold)
        self.factory = factory
        self.codec = codec
        self.novel = factory(codec)
        assert self.cold > 0 and self.cold % PAGE == 0
        for rank in (r0, r1):
            assert rank.size and np.all(np.diff(rank) > 0)
            assert rank[0] >= 0 and rank[-1] < self.cold
        masks = [np.zeros(self.cold, dtype=bool) for _ in (r0, r1)]
        masks[0][r0] = masks[1][r1] = True
        m0, m1 = masks
        domain = (m0 & m1, m0 & ~m1, ~m0 & m1, ~(m0 | m1))
        self.stores = {name: factory(codec) for name in FIELDS}
        self.sizes = {name: int(mask.sum()) for name, mask in zip(FIELDS, domain, strict=True)}
        self.bitmaps = tuple(np.packbits(shared[rank], bitorder="little").tobytes()
                             for shared, rank in ((m1, r0), (m0, r1)))
        self.initial_writes = {}
        for (name, store), mask in zip(self.stores.items(), domain, strict=True):
            if mask.any():
                self.initial_writes[name] = store.append(padded_words(cold[mask]))
        self.appends = []

    def add(self, arriving):
        self.appends.append(self.novel.append(arriving))

    def resident_bytes(self):
        return (sum(store.resident_bytes() for name, store in self.stores.items() if self.sizes[name])
                + (self.novel.resident_bytes() if self.novel.rows else 0)
                + sum(aligned_size(len(bits), LINE) for bits in self.bitmaps))


class QueryKeys:
    def __init__(self, writer, phase, rank, m, suffix):
        assert writer.cold + writer.novel.rows == m
        self.writer = writer
        self.phase = phase
        self.rank = rank
        self.m = m
        self.suffix = suffix
        self.rank_B = 0
        self.bitmap_B = 0
        self.full = False
        empty = np.empty((0, WIDTH), dtype="<u2")
        self.partitions = {name: backing.reader(empty) for name, backing in writer.stores.items()}
        self.recent = writer.novel.reader(suffix)
        self._has_subset = False

    def __getitem__(self, order):
        """One addressed batch in the original chronological calculation order."""
        assert not self._has_subset
        self._has_subset = True
        p = self.writer.cold
        r = len(self.rank)
        assert np.array_equal(order[:r], self.rank) and np.array_equal(order[r:], np.arange(p, self.m+len(self.suffix)))
        raw = self.writer.bitmaps[self.phase]
        self.bitmap_B = aligned_size(len(raw), LINE)
        shared = np.unpackbits(np.frombuffer(raw, dtype="u1"), count=r, bitorder="little").astype(bool)
        unique = ~shared
        first = self.partitions["shared"]
        second = self.partitions["cold_only" if self.phase == 0 else "last_only"]
        n_shared = int(shared.sum())
        selected = np.empty((len(order), WIDTH), dtype="<u2")
        selected[:r][shared] = first[:n_shared]
        selected[:r][unique] = second[:r-n_shared]
        selected[r:] = self.recent[:len(order)-r]
        return selected

    def complete(self, other, chosen):
        assert self._has_subset and not self.full
        self.full = True
        self.rank_B = aligned_size(len(other) * 2, LINE)
        other_only = np.setdiff1d(other, self.rank, assume_unique=True)
        omitted = np.ones(self.writer.cold, dtype=bool)
        omitted[self.rank] = False
        omitted[other_only] = False
        missing_bank = "last_only" if self.phase == 0 else "cold_only"
        assert len(other_only) == self.writer.sizes[missing_bank]
        assert int(omitted.sum()) == self.writer.sizes["complement"]
        all_words = np.empty((self.m+len(self.suffix), WIDTH), dtype="<u2")
        all_words[chosen["raw_ids"]] = chosen["raw"]
        all_words[other_only] = self.partitions[missing_bank][:len(other_only)]
        all_words[np.flatnonzero(omitted)] = self.partitions["complement"][:int(omitted.sum())]
        return all_words

    def ledger(self):
        regions = {name: reader.ledger() for name, reader in self.partitions.items()}
        return {**regions, "chronological_append_and_suffix": self.recent.ledger(),
                "selected_rank_bitmap_B": self.bitmap_B, "second_rank_on_dense_B": self.rank_B}


def ledger_bytes(ledger):
    return sum(sum(value.values()) if isinstance(value, dict) else value for value in ledger.values())


def replay(fourier, writes, published, rank_path, words, schedule, fallback_fixture=False):
    d = fourier.d
    exact_subset, exact_complete = d.raw_subset, d.complete
    directory = {}
    offset_results = []
    selected_counts = [65536] * 4

    def getter(phase, offset, forced=False):
        def pay_exact(q, original, ids, m, n):
            latest = ids[ids >= published.cold]
            assert np.array_equal(latest, np.arange(published.cold, m))
            assert len(original) == n
            reader = QueryKeys(published, phase, ids[:len(ids)-len(latest)], m, words[m:n])
            directory["reader"] = reader
            return exact_subset(q, reader, ids, m, n)

        def pay_remainder(q, original_keys, original_values, m, chosen, store, side_B):
            reader = directory["reader"]
            other = np.frombuffer(rank_path[1-phase].read_bytes(), "<u2").astype(int)
            packed_words = reader.complete(other, chosen)
            outcome = exact_complete(q, packed_words, original_values, m, chosen, store, side_B)
            all_K = ledger_bytes(reader.ledger())
            outcome["packed_exact_and_secondary_rank_K_B"] = all_K
            outcome["K_B"] = all_K + side_B
            return outcome

        with patch.object(d, "raw_subset", pay_exact), patch.object(d, "complete", pay_remainder):
            base = fourier.run(phase, selected_counts, fourier.CORE, force=forced, offset=offset)
        observed = directory.pop("reader").ledger()
        side = sum(base[name] for name in ("rank_B", "header_B", "coefficient_B", "descriptor_B"))
        cost = side + ledger_bytes(observed)
        if not base["issued"]:
            assert base["complete"]["K_B"] == cost
        archived = fourier.OUT / ("fallback.json" if forced else f"paid-{offset}.json")
        control = json.loads(archived.read_bytes())
        assert base["issued"] == control["issued"] and base["per_head"] == control["per_head"]
        assert base["query_V"] == control["query_V"] and base["pivot"] == control["pivot"]
        if base["issued"]:
            assert base["output_sha256"] == control["output_sha256"]
            assert base["stops"] == control["stops"] and base["checks"] == control["checks"]
            for omitted in ("complement", "last_only" if phase == 0 else "cold_only"):
                assert not any(observed[omitted].values())
            words_hash = base["output_sha256"]
        else:
            assert base["failed"] == control["failed"]
            assert base["complete"]["output_FP32_sha256"] == control["complete"]["output_FP32_sha256"]
            assert base["complete"]["directed_RMS_bounds"] == control["complete"]["directed_RMS_bounds"]
            words_hash = base["complete"]["output_FP32_sha256"]
        return dict(
            offset=offset, phase=phase, pool=base["pool"], visible=base["visible"],
            issued=base["issued"], reason=base.get("failed"), word_sha256=words_hash,
            packed_K_B=cost, packed_exact_and_bitmap_reads_B=ledger_bytes(observed),
            native_byte_ledger=observed, original_raw_K_B=control["query_K"],
            original_V_B=base["query_V"], original_norm_B=base["norm_B"],
            unchanged_summary_reads_B=side, baseline_receipt_sha256=file_digest(archived),
            ordinary_fraction_upper=base["original_ordinary_fraction_upper"],
            omitted_keys=base["untouched_complement"], sampled_word_checks=base.get("checks"),
            exact_dense_word_checks=base.get("complete", {}).get("directed_RMS_bounds"),
        )

    for offset in schedule:
        if offset:
            start = published.cold + published.novel.rows
            published.add(words[start:start+PAGE])
            extra = published.appends[-1]
            writes.append(dict(offset=offset, backing=extra, root_B=LINE,
                               fused_K_B=transferred(extra) + LINE))
        row = getter(int(offset > 191), offset)
        row["resident_K_B"] = published.resident_bytes() + writes[0]["root_B"] + (len(writes)-1)*LINE
        row["resident_K_B"] += (row["visible"]-row["pool"])*NATIVE_ROW_BYTES
        offset_results.append(row)
    boundary = None
    if fallback_fixture:
        # Use a writer still pinned to the cold snapshot for the forced dense branch.
        old = published.novel
        published.novel = published.factory(published.codec)
        try:
            boundary = getter(0, 0, True)
        finally:
            published.novel = old
    return offset_results, boundary


def lifecycle(fourier, own, writes, matched):
    comparators = {}
    case = fourier.CASE
    for offsets in ((0, 383), OFFSETS):
        selected = [r for r in own if r["offset"] in offsets]
        assert tuple(r["offset"] for r in selected) == offsets
        tail = case["common_write_B"]["cold_raw_K_tail_B"] + offsets[-1] * NATIVE_ROW_BYTES
        own_keys = tail + sum(stage["fused_K_B"] for stage in writes)
        visible = own[-1]["visible"]
        shared_publish = visible*NATIVE_ROW_BYTES + 4*LINE
        ours_q = sum(r["packed_K_B"] + r["original_V_B"] + r["original_norm_B"] for r in selected)
        ours = ours_q + own_keys + shared_publish
        arms = {}
        for layout in ("signed","split"):
            key = tail + sum(stage["layouts"][layout]["fused_K_write_B"] for stage in case["publication"])
            rows = [matched[r["offset"]] for r in selected]
            query = sum(r[layout]["query_K_B"] + r["common"]["V_B"] + r["common"]["norm_read_B"] for r in rows)
            arms[layout] = dict(fused_key_publication_B=key, joint_query_B=query,
                                joint_fused_total_B=query+key+shared_publish, savings_B=query+key+shared_publish-ours)
        comparators[str(len(offsets))] = dict(packed_fused_K_B=own_keys, joint_query_B=ours_q,
                                             joint_fused_total_B=ours, matched=arms)
    return comparators


def main():
    args = ArgumentParser(description=__doc__)
    for name in ("root_packet", "matched_four_seals", "out"):
        args.add_argument(name, type=Path)
    a = args.parse_args()
    sys.path.insert(0, str(a.root_packet))
    import serve_root as fourier
    modpath = fourier.REPO / "artifacts/kv-cache-reuse/rolling-pilots/regional-hull/packed-backing"
    sys.path.insert(0, str(modpath))
    import packed_backing as packed
    assert file_digest(Path(packed.__file__)) == PACKED_BACKING_PIN
    fit_archive = fourier.RAW / "ruler-65536/layer_17.npz"
    assert file_digest(fit_archive) == TRAIN_PIN
    with np.load(fit_archive, allow_pickle=False) as native:
        bank = packed.encode_bank(native["k"][:,0])
    native_path = fourier.RAW / fourier.HISTORY / "layer_17.npz"
    assert file_digest(native_path) == fourier.CASE["archive_sha256"]
    with np.load(native_path, allow_pickle=False) as native:
        words = native["k"][:,0]
    phase_paths = [fourier.OUT / f"physical-{fourier.CORE}-{phase}" for phase in range(2)]
    ranks = [path / "rank.bin" for path in phase_paths]
    published = PublishedKeys(bank, packed.Backing, words[:fourier.M0],
                              *(np.frombuffer(p.read_bytes(), "<u2").astype(int) for p in ranks))
    root_B = sum(aligned_size(p.stat().st_size, LINE) for path in phase_paths for p in path.iterdir())
    bitmap_B = sum(aligned_size(len(bits), LINE) for bits in published.bitmaps)
    kernel_writes = sum(transferred(s) for s in published.initial_writes.values())
    writes = [dict(offset=0, backing=published.initial_writes, root_B=root_B, bitmap_B=bitmap_B,
                   fused_K_B=kernel_writes + root_B + bitmap_B)]
    rows, boundary = replay(fourier, writes, published, ranks, words, OFFSETS,
                            fourier.NOMINAL == 65536 and "pg19-32768" in fourier.CAL)
    matched_all = json.loads(a.matched_four_seals.read_bytes())
    candidates = next(x for x in matched_all["cases"] if x["nominal"] == fourier.NOMINAL)
    matched = {row["offset"]: row for row in candidates["rows"]}
    data = dict(version=1, nominal=fourier.NOMINAL, calibration=list(fourier.CAL),
                original_archive_sha256=fourier.CASE["archive_sha256"], phases=fourier.POSITIONS,
                tape_seed="original Li marks", rank_wire_sha256=[file_digest(p) for p in ranks],
                cold_partition_rows=published.sizes, publication=writes, query=rows, dense_fixture=boundary,
                cold_original_input_pass_B=fourier.M0*NATIVE_ROW_BYTES,
                lifecycle=lifecycle(fourier, rows, writes, matched))
    a.out.write_text(json.dumps(data, indent=2, sort_keys=True)+"\n")
    print(fourier.NOMINAL, [(r["offset"], r["issued"], r["original_raw_K_B"]-r["packed_K_B"]) for r in rows])
    print(json.dumps(data["lifecycle"], indent=2))


if __name__ == "__main__":
    main()
