import argparse
from collections import Counter
from dataclasses import dataclass
import gzip
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np


BASELINE = "ca646452ef26f22fd6d5a2d1b9fb48aa347ff288"
GREEDY = Path("artifacts/kv-cache-reuse/greedy-manifest.json")
MIDDLE = Path("artifacts/rekv-engineering/panel/pins/middle-manifest.json")
LINE, ROW_SIZE, PAGE, RING = 128, 1024, 128, 192
PENDING_SIZE, TILE_SIZE, SPILL = 640, 2097152, 65535


@dataclass(frozen=True)
class Inputs:
    artifact: Path
    captures: Path
    archives: Path
    middle_tokens: Path


def cli():
    parser = argparse.ArgumentParser(description="Independently verify the growing layer-0 evidence.")
    parser.add_argument("artifact", type=Path, help="Directory with the growing-layer0 receipt and source files")
    parser.add_argument("captures", type=Path, help="Directory with fresh/, holdout/, archived-projections/, and checkpoint/")
    parser.add_argument("archives", type=Path, help="Directory with the published greedy BF16 archives")
    parser.add_argument("middle_tokens", type=Path, help="Directory with the pinned middle-panel source tokens")
    return Inputs(**vars(parser.parse_args()))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes())


def file_hash(path):
    with path.open("rb") as stream:
        from hashlib import file_digest
        return file_digest(stream, "sha256").hexdigest()


def hash_words(words):
    return sha256(words.tobytes()).hexdigest()


def align(amount):
    return ((amount + 127) // 128) * 128


def round_native_bits(vectors):
    integer = vectors.view("u4")
    upper = integer >> 16
    lower = integer & 0xffff
    return (upper + ((lower > 0x8000) | ((lower == 0x8000) & ((upper & 1) == 1)))).astype("<u2")


def native_float(words):
    return (words.astype("u4") * np.uint32(65536)).view("float32")


def regenerate(key, absolute_rows):
    frequency = np.reciprocal(np.power(np.float32(1000000), np.arange(64, dtype="float32") / 64))
    phase = np.asarray(absolute_rows, dtype="float32")[:, None] * frequency[None, :]
    cosine = native_float(round_native_bits(np.cos(phase)))[:, None, :]
    sine = native_float(round_native_bits(np.sin(phase)))[:, None, :]
    source = native_float(key)
    rotated = np.concatenate((-source[..., 64:], source[..., :64]), axis=2)
    product = native_float(round_native_bits(source * np.tile(cosine, (1, 1, 2))))
    shifted = native_float(round_native_bits(rotated * np.tile(sine, (1, 1, 2))))
    return round_native_bits(product + shifted)


def read_job(inputs, kind, name):
    if kind == "archive":
        pin = next(x for x in load(GREEDY)["prompts"] if x["id"] == name)
        tokenfile = inputs.archives / name / "token_ids.npy"
        layer = inputs.archives / name / "layer_00.npz"
        projection_path = inputs.captures / "archived-projections" / f"{name}-pre-rope.npz"
        with np.load(layer) as data, np.load(projection_path) as projection:
            pre, post, value, q, qpos = projection["key"], data["k"], data["v"], data["q"], data["query_positions"]
            assert np.array_equal(value, projection["value"])
        npre = pin["prefill_length"]
        keys = pin["operand_sha256_le_u16"]["0"]
        assert [hash_words(a) for a in (post, value, q)] == [keys[k] for k in ("k", "v", "q")]
        assert file_hash(layer) == pin["layer_file_sha256"]["layer_00.npz"]
        assert file_hash(tokenfile) == pin["token_file_sha256"]
        assert pin["query_positions"] == qpos.tolist()
        stage = [(0, npre, "prefill"), *[(i, i+1, "decode") for i in range(npre, pin["length"])]]
        files = [tokenfile, layer, projection_path]
        generated = pin["generated_ids"]
        expected_token_digest = pin["token_ids_sha256_le_u32"]
        queries = dict(zip(qpos, q))
    else:
        native = inputs.captures / kind
        capture = load(native / "native.json")
        pin = next(x for x in capture["prompts"] if x["id"] == name)
        pin_src = next(x for x in load(MIDDLE)["prompts"] if x["id"] == name)
        tokenfile = native / name / "token_ids.npy"
        layer = native / name / "layer_00.npz"
        with np.load(layer) as data:
            pre, post, value = data["key_pre"], data["key"], data["value"]
        npre = pin["prefill_rows"]
        source_tokens = np.load(inputs.middle_tokens / name / "token_ids.npy")
        assert hash_words(source_tokens) == pin_src["token_ids_sha256_le_u32"] == pin["source_sha256_le_u32"]
        assert len(source_tokens) == pin["source_rows"]
        assert np.array_equal(source_tokens[:npre], np.load(tokenfile)[:npre])
        keys = pin["operand_sha256_le_u16"]["0"]
        assert [hash_words(a) for a in (pre, post, value)] == [keys[k] for k in ("key_pre", "key", "value")]
        drift = [tuple(row) for row in pin["schedule"]]
        stage = [(i, min(i + 384, npre), "prefill") for i in range(0, npre, 384)]
        stage.extend((i, i+1, "decode") for i in range(npre, pin["rows"]))
        assert stage == drift
        files = [tokenfile, layer]
        generated = pin["generated"]
        expected_token_digest = pin["tokens_sha256_le_u32"]
        queries = {}
    tokens = np.load(tokenfile)
    assert tokens.dtype == "<u4" and all(a.dtype == "<u2" and a.shape == (len(tokens),2,128) for a in (pre,post,value))
    assert hash_words(tokens) == expected_token_digest
    assert hash_words(tokens[:npre]) == pin["prefill_sha256_le_u32"]
    assert tokens[npre:].tolist() == generated
    return tokens, pre, post, value, npre, stage, queries, {p.name: file_hash(p) for p in files}


def traffic(events):
    read = (LINE * events["table_line_reads"] + events["prototype_compare_reads"] + events["tokenbook_read_bytes"]
            + events["seal_pending_read_bytes"] + events["seal_raw_value_read_bytes"] + events["spill_key_read_bytes"])
    write = (LINE * events["table_line_writes"] + events["table_initialize_bytes"] + events["tokenbook_write_bytes"]
             + events["ids_write_bytes"] + events["prototype_write_bytes"] + events["pending_write_bytes"]
             + events["raw_append_write_bytes"] + events["header_write_bytes"] + events["spill_write_bytes"])
    return {"read_bytes": read, "written_bytes": write}


def lru_add(recency, ref):
    if ref in recency:
        recency.remove(ref)
        recency.append(ref)
        return 0
    recency.append(ref)
    if len(recency) == 257:
        del recency[0]
    return 1


def audit_arm(label, slots, receipt, tokens, pre, post, value, prefill, stage, queries):
    identities, slots_used = {}, {}
    refs, prototypes, spill_positions = [], [], []
    ring = np.empty((RING, 2, 2, 128), dtype="<u2")
    raw = np.stack((post, value), axis=1)
    counts = Counter(table_initialize_bytes=slots * 16)
    recency = []
    misses = 0
    stages = {done: phase for _, done, phase in stage}
    ledgers = {r["position"] + 1: r for r in receipt["calls"]}
    seal_ledgers = {r["visible_rows"]: r for r in receipt["seals"]}
    total_scans = Counter()
    writer_prefill = None
    decoded_rows = []
    exact_class_counter = 0

    def scan_bill(n):
        p = len(refs)
        s = len(spill_positions)
        d = len(prototypes)
        common = 128 + 2*p + ROW_SIZE*(n-p+s)
        return {"cold": common + ROW_SIZE*d, "bounded": common + ROW_SIZE*misses}

    def audit_scan(n, entry):
        assert entry["external_scan_bytes"] == scan_bill(n)
        assert entry["writer"] == traffic(counts)
        assert entry["cold_prototype_loads"] == len(prototypes)
        assert entry["bounded_prototype_loads"] == misses
        assert entry["raw_spill_rows"] == len(spill_positions)
        assert entry["spill_query_bytes"] == ROW_SIZE * len(spill_positions)
        assert entry["raw_tail_bytes"] == ROW_SIZE * (n-len(refs))

    for n in range(1, len(tokens)+1):
        counts["raw_append_write_bytes"] += ROW_SIZE
        counts["pending_write_bytes"] += PENDING_SIZE
        ring[(n-1) % RING] = raw[n-1]
        sealed = max(0, (n-64)//128) * 128
        assert n - sealed <= 191
        if sealed != len(refs):
            assert n-len(refs) == 192 and n-sealed == 64
            first = len(refs)
            prior_classes = len(prototypes)
            prior_spills = len(spill_positions)
            for k in range(first, sealed):
                identity = struct.pack("<I", int(tokens[k])) + pre[k].tobytes() + value[k].tobytes()
                class_id = identities.get(identity, SPILL)
                if class_id == SPILL and len(identities) < slots//2:
                    class_id = len(identities)
                    identities[identity] = class_id
                    prototypes.append(np.stack((pre[k], value[k])))
                tag = int.from_bytes(sha256(identity).digest()[:8], "little")
                address = tag & (slots - 1)
                while address in slots_used:
                    counts["table_line_reads"] += 1
                    old_tag, old_id = slots_used[address]
                    if old_tag == tag and identity[:4] == old_id[:4]:
                        counts["prototype_compare_reads"] += ROW_SIZE
                        if identity == old_id:
                            break
                    address = (address + 1) & (slots - 1)
                else:
                    counts["table_line_reads"] += 1
                    if class_id != SPILL:
                        slots_used[address] = tag, identity
                        counts["table_line_writes"] += 1
                        counts["prototype_write_bytes"] += ROW_SIZE
                assert len(slots_used) == len(prototypes)
                if class_id == SPILL:
                    spill_positions.append(k)
                else:
                    misses += lru_add(recency, class_id)
                refs.append(class_id)
            counts["ids_write_bytes"] += 2 * PAGE
            counts["hash_input_bytes"] += (4+ROW_SIZE) * PAGE
            counts["seal_pending_read_bytes"] += PENDING_SIZE * PAGE
            counts["seal_raw_value_read_bytes"] += 512 * PAGE
            if len(spill_positions) != prior_spills:
                counts["spill_key_read_bytes"] += 512 * (len(spill_positions)-prior_spills)
                counts["spill_write_bytes"] += ROW_SIZE * (len(spill_positions)-prior_spills)
            if len(prototypes) != prior_classes:
                start_byte = 4 * prior_classes
                full_bytes = start_byte - start_byte % LINE
                counts["tokenbook_read_bytes"] += LINE * (start_byte != full_bytes)
                counts["tokenbook_write_bytes"] += align(4 * len(prototypes)) - full_bytes
            row = seal_ledgers[n]
            assert row["sealed_rows"] == sealed
            assert row["phase"] == ("prefill" if n <= prefill else "decode")
            check = row["dictionary"][label]
            assert check["new_prototypes"] == len(prototypes) - prior_classes
            assert check["new_spill_rows"] == len(spill_positions) - prior_spills
            assert check["previous_prototype_hits"] == sum(ref < prior_classes for ref in refs[first:sealed])
            audit_scan(n, check)
            segment = np.empty((PAGE, 2, 2, 128), dtype="<u2")
            class_positions = np.array([i for i in range(first, sealed) if refs[i] != SPILL], dtype=np.int64)
            class_ids = [refs[i] for i in class_positions]
            segment[class_positions-first] = np.asarray([prototypes[r] for r in class_ids])
            segment[class_positions-first, 0] = regenerate(segment[class_positions-first, 0], class_positions)
            for i in range(first, sealed):
                if refs[i] == SPILL:
                    segment[i-first] = ring[i % RING]
            np.testing.assert_array_equal(segment, raw[first:sealed])
            decoded_rows.append(segment)
            if prior_classes <= 2048 < len(prototypes):
                exact_class_counter = n
        if n in stages:
            counts["header_write_bytes"] += LINE
            tail = ring[np.arange(sealed, n) % RING]
            np.testing.assert_array_equal(tail, raw[sealed:n])
        if n == prefill:
            writer_prefill = traffic(counts)
        if n in ledgers:
            assert ledgers[n]["dense_bytes"] == n*ROW_SIZE
            audit_scan(n, ledgers[n]["dictionary"][label])
            total_scans.update(scan_bill(n))
        if str(n) in receipt["full_reader_checks"]:
            rebuilt = np.concatenate([*decoded_rows, tail])
            np.testing.assert_array_equal(rebuilt, raw[:n])
            observed = receipt["full_reader_checks"][str(n)][label]
            key_hash, value_hash = hash_words(rebuilt[:,0]), hash_words(rebuilt[:,1])
            fresh, fresh_misses = [], 0
            for ref in refs:
                if ref != SPILL:
                    fresh_misses += lru_add(fresh, ref)
            assert fresh_misses == misses
            for mode in ("cold","bounded"):
                assert observed[mode]["checked_words"] == rebuilt.size
                assert observed[mode]["key"] == key_hash and observed[mode]["value"] == value_hash
                if n-1 in queries:
                    from joint_v2 import attention, raw_tiles
                    q = queries[n-1]
                    out = attention(q, raw_tiles(rebuilt[:,0], rebuilt[:,1], n))
                    oracle = attention(q, raw_tiles(post, value, n))
                    assert out.tobytes() == oracle.tobytes()
                    assert hash_words(out) == observed[mode]["chronological_attention_sha256_le_f64"]
    assert len(refs) == max(0, (len(tokens)-64)//128)*128
    assert len(refs) + raw[len(refs):].shape[0] == len(tokens)
    final = receipt["totals"][label]
    assert final["full_writer_counts"] == dict(counts)
    assert final["classes"] == len(prototypes)
    assert final["first_spill_position"] == (spill_positions[0] if spill_positions else None)
    assert final["prefill_writer"] == writer_prefill
    assert final["total_writer"] == traffic(counts)
    assert final["append_writer"] == {k: v-writer_prefill[k] for k,v in traffic(counts).items()}
    assert final["decode_reads"] == dict(total_scans)
    assert final["lifetime_bytes"] == {k:v+sum(traffic(counts).values()) for k,v in total_scans.items()}
    oracle_scans = [min(r["exact_bytes"].values()) for r in receipt["calls"]]
    exact_floor = ROW_SIZE * len(oracle_scans) + sum(oracle_scans)
    assert receipt["optimistic_exact_lifetime_floor_bytes"] == exact_floor
    fixed = min(receipt["exact_totals"], key=lambda k: receipt["exact_totals"][k]["lifetime_bytes"])
    denom = receipt["exact_totals"][fixed]["lifetime_bytes"]
    assert receipt["best_fixed_exact"] == fixed
    assert all(final["lifetime_bytes"][k]/denom == final["ratio_of_best_fixed_exact_lifetime"][k] for k in total_scans)
    assert all(final["lifetime_bytes"][k]/exact_floor == final["ratio_of_optimistic_exact_lifetime_floor"][k] for k in total_scans)
    differences = sorted(r["dictionary"][label]["external_scan_bytes"]["bounded"] - read for r,read in zip(receipt["calls"],oracle_scans))
    assert final["warm_delta_from_best_exact_bytes"]["bounded"]["p95"] == differences[(len(differences)*95-1)//100]
    entries, d = min(len(prototypes), 256), len(prototypes)
    tokenbook = align(4*d)
    persisted = LINE + 2*len(refs) + ROW_SIZE*(d+len(spill_positions)+RING) + tokenbook
    storage = final["storage"]
    assert storage["writer_table_bytes"] == 16*slots
    assert storage["total_backing_reserved_bytes"] == persisted + slots*16 + PENDING_SIZE*RING
    assert storage["bounded_reader_fast_peak_bytes"] == TILE_SIZE + entries*ROW_SIZE + align(2*d) + align(6*entries)
    assert storage["cold_reader_fast_peak_bytes"] == TILE_SIZE + d*ROW_SIZE
    later_hit = None
    if spill_positions:
        first = spill_positions[0]
        later_hit = next(i for i in range(first + 1, len(refs)) if refs[i] != SPILL)
        assert refs.index(refs[later_hit]) < first
    hits = len(refs) - len(spill_positions) - misses
    print(label, f"classes={d} first_above_2048_at_n={exact_class_counter} first_spill={final['first_spill_position']}",
          f"spills={len(spill_positions)} hits={hits} misses={misses} hit_after_spill={later_hit}",
          f"final_scan={scan_bill(len(tokens))} prefill_writer={sum(writer_prefill.values())}",
          f"decode_writer={sum(final['append_writer'].values())} range_tail={min(r['dictionary'][label]['raw_tail_bytes'] for r in receipt['calls'])//1024}..{max(r['dictionary'][label]['raw_tail_bytes'] for r in receipt['calls'])//1024}",
          f"checked_words={sum(check[label]['bounded']['checked_words'] for check in receipt['full_reader_checks'].values())}",
          f"writer_phase_total={sum(traffic(counts).values())} bound_lifetime={final['lifetime_bytes']['bounded']}",
          f"ratios=({100*final['lifetime_bytes']['bounded']/denom:.6f}%,{100*final['lifetime_bytes']['bounded']/exact_floor:.6f}%)")


def check_boundary(boundary):
    cycle = [i % 257 for i in range(768)]
    recency = []
    misses = sum(lru_add(recency, i) for i in cycle)
    ledger = boundary["cyclic_257"]["calls"][0]["dictionary"]["large"]
    assert misses == ledger["bounded_prototype_loads"] == 768
    byte_bill = LINE + 2*len(cycle) + ROW_SIZE*(896-len(cycle)+misses)
    assert ledger["external_scan_bytes"]["bounded"] == byte_bill == 919168
    assert 896 * ROW_SIZE == 917504
    identities = {}
    sequence = []
    for token, word in [(0,0),(0,0x8000),(1,0x3f80),(0,0),(1,0x3f80),(0,0x8000)]:
        identity = (token, struct.pack("<H", word))
        if identity not in identities and len(identities) < 2:
            identities[identity] = len(identities)
        sequence.append(identities.get(identity,SPILL))
    assert sequence == boundary["tiny_overflow"]["first_six_class_ids"] == [0,1,SPILL,0,SPILL,1]
    assert boundary["tiny_overflow"]["first_spill"] == 2
    print("controls", misses, byte_bill, byte_bill-896*ROW_SIZE, sequence)


def check_source_overlap(inputs, heldout):
    """Count exact token windows shared with the original development prefills."""
    development = load(GREEDY)["prompts"]
    width = 512
    expected = {
        "pg19-test-26493-16384": (15742, 0),
        "ruler-niah_multikey_1-seed-41-16384": (15742, 13796),
    }

    def windows(ids):
        return [ids[i:i + width].tobytes() for i in range(len(ids) - width + 1)]

    for target in heldout["prompts"]:
        name = target["id"]
        captured = np.load(inputs.captures / "holdout" / name / "token_ids.npy")
        reference = windows(captured[:target["prefill_rows"]])
        union = set()
        for pin in development:
            if pin["workload"] != name.split("-")[0]:
                continue
            dev_tokens = np.load(inputs.archives / pin["id"] / "token_ids.npy")
            known = set(windows(dev_tokens[:pin["prefill_length"]]))
            matched = sum(row in known for row in reference)
            print("Shared prefill windows", width, name, pin["id"], matched)
            if name == "ruler-niah_multikey_1-seed-41-16384" and pin["id"] == "ruler-niah_multikey_1-seed-40-16384":
                assert matched == 12746
            union.update(known)
        combined = sum(row in union for row in reference)
        assert (len(reference), combined) == expected[name]
        print("Shared across development prefills", width, name, combined, "of", len(reference))


def main():
    inputs = cli()
    evidence = load(inputs.artifact / "evidence.json.gz")
    assert evidence["baseline_revision"] == BASELINE
    assert all(file_hash(inputs.artifact / p) == expected for p, expected in evidence["source_sha256"].items())
    located = {
        "fresh_native_manifest": inputs.captures / "fresh" / "native.json",
        "holdout_native_manifest": inputs.captures / "holdout" / "native.json",
        "archived_projection_verification": inputs.captures / "archived-projections" / "projection-results.json",
    }
    assert all(file_hash(located.get(p, Path(p))) == expected for p, expected in evidence["base_file_sha256"].items())
    call_total = 0
    word_total = 0
    large_floor_wins = 0
    capped_floor_wins = 0
    for kind in ("fresh","holdout"):
        group = "fresh_development" if kind == "fresh" else "holdout"
        path = inputs.captures / kind / "native.json"
        native = load(path)
        assert evidence["native_capture"][group] == native
        assert file_hash(path) == evidence["base_file_sha256"][f"{kind}_native_manifest"]
        assert native["source_pin_sha256"] == file_hash(MIDDLE)
        for file, digest in native["checkpoint_sha256"].items():
            assert file_hash(inputs.captures / "checkpoint" / file) == digest
    for k, receipt in evidence["results"].items():
        kind, name = k.split(":")
        tokens, pre, post, value, prefill, stage, queries, files = read_job(inputs, kind, name)
        assert files == receipt["input_file_sha256"]
        assert hash_words(tokens) == receipt["token_sha256_le_u32"]
        assert {k:hash_words(a) for k,a in zip(("pre","post","value"),(pre,post,value))} == receipt["operand_sha256_le_u16"]
        np.testing.assert_array_equal(regenerate(pre, np.arange(len(pre))), post)
        assert receipt["prefill_rows"] == prefill
        assert receipt["decode_calls"] == len(tokens)-prefill
        expected_seals = list(range(RING,len(tokens)+1,128))
        assert [event["visible_rows"] for event in receipt["seals"]] == expected_seals
        assert [row["position"] for row in receipt["calls"]] == list(range(prefill,len(tokens)))
        print(k, "seal n during decode", [n for n in expected_seals if n > prefill], flush=True)
        for label, slots in (("large",16384),("capped",4096)):
            audit_arm(label, slots, receipt, tokens, pre, post, value, prefill, stage, queries)
        call_total += receipt["decode_calls"]
        word_total += sum(check["large"]["cold"]["checked_words"] for check in receipt["full_reader_checks"].values())
        large_floor_wins += receipt["totals"]["large"]["ratio_of_optimistic_exact_lifetime_floor"]["bounded"] < 1
        capped_floor_wins += receipt["totals"]["capped"]["ratio_of_optimistic_exact_lifetime_floor"]["bounded"] < 1
    assert call_total == 1539 and word_total == 288856064
    assert large_floor_wins == 8 and capped_floor_wins == 9
    print("Total calls, complete checkpoint words per table and reader", call_total, word_total)
    check_boundary(evidence["boundary_fixtures"])
    check_source_overlap(inputs, evidence["native_capture"]["holdout"])


if __name__ == "__main__":
    main()

