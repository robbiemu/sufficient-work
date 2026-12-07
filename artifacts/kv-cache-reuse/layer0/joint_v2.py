"""Joint pre-RoPE K/V prototypes, matched exact/two-bit-tag V baselines, and replay."""
import argparse
from collections import OrderedDict
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import struct
from tempfile import TemporaryDirectory

import numpy as np

from coded_values import pack_values
from physical import DIM, GROUPS, KEY_BYTES, LINE, align, digest, hash_path, rotate, unpack

PAIR_BYTES = 2 * KEY_BYTES
MAGIC = b"JOINTKV2"
HEADER = struct.Struct("<8sIII")
TILE = 128
CACHE_ENTRIES = 256
Q_PER_GROUP = 6
SCALE = DIM ** -0.5


def write_store(root, tokens, key, value, pool):
    """Intern only the actual BF16 projections of each arriving token."""
    root.mkdir()
    assert key.shape == value.shape == (len(tokens), GROUPS, DIM)
    assert key.dtype == value.dtype == np.dtype("<u2")
    classes = {}
    repeat_token_prototypes = 0
    seen = set()
    pos = np.arange(len(tokens))
    with (root / "prototypes.bin").open("wb") as protos, (root / "indices.bin").open("wb") as indices, (root / "tokens.bin").open("wb") as tokenbook:
        for start in range(0, pool, TILE):
            stop = min(start + TILE, pool)
            ids = np.empty(stop-start, dtype="<u2")
            for i, p in enumerate(range(start, stop)):
                token = int(tokens[p])
                row = key[p].tobytes() + value[p].tobytes()
                evidence = (token, row)
                if evidence not in classes:
                    assert len(classes) <= 65535
                    classes[evidence] = len(classes)
                    protos.write(row)
                    tokenbook.write(struct.pack("<I", token))
                    repeat_token_prototypes += token in seen
                    seen.add(token)
                ids[i] = classes[evidence]
            indices.write(ids.tobytes())
        indices.write(bytes(align(indices.tell()) - indices.tell()))
        tokenbook.write(bytes(align(tokenbook.tell()) - tokenbook.tell()))
    with (root / "tail.bin").open("wb") as tail:
        for start in range(pool, len(tokens), TILE):
            stop = min(start + TILE, len(tokens))
            span = slice(start, stop)
            packed = np.stack((rotate(key[span], pos[span]), value[span]), axis=1)
            tail.write(packed.tobytes())
    meta = HEADER.pack(MAGIC, pool, len(classes), PAIR_BYTES).ljust(LINE, b"\0")
    (root / "header.bin").write_bytes(meta)
    sizes = {f.name:f.stat().st_size for f in root.iterdir()}
    assert sizes == {"header.bin":LINE, "prototypes.bin":PAIR_BYTES * len(classes),
                     "indices.bin":align(pool*2), "tokens.bin":align(len(classes)*4),
                     "tail.bin":PAIR_BYTES*(len(tokens)-pool)}
    return dict(raw_pre_rope_input_bytes=PAIR_BYTES*len(tokens), local_raw_tail_rows=len(tokens)-pool,
                intern_key_bytes=(PAIR_BYTES+4)*pool, token_classes=len(seen), prototypes=len(classes),
                variant_prototypes=repeat_token_prototypes, hash_entries=len(classes),
                aligned_file_writes=sizes, total_file_writes=sum(sizes.values()))


def cold_tiles(root, n, bill, cache_entries=None):
    """Yield chronological row tiles; charge reads at the physical layout boundary."""
    meta = (root / "header.bin").read_bytes()
    assert len(meta) == LINE
    magic, pool, classes, width = HEADER.unpack_from(meta)
    assert magic == MAGIC and width == PAIR_BYTES and pool <= n
    assert pool % TILE == 0
    bill.update(header_bytes=LINE, prototype_bytes=0, prototype_reads=0,
                index_bytes=0, raw_tail_bytes=0, whole_sequence_spool_bytes=0)
    with (root / "prototypes.bin").open("rb", buffering=0) as protos, (root / "indices.bin").open("rb", buffering=0) as indices, (root / "tail.bin").open("rb", buffering=0) as tail:
        if cache_entries is None:
            physical = protos.read(classes * PAIR_BYTES)
            assert len(physical) == classes * PAIR_BYTES
            table = np.frombuffer(physical, dtype="<u2").reshape(classes, 2, GROUPS, DIM)
            bill["prototype_bytes"] = len(physical)
            bill["prototype_reads"] = 1
        else:
            cache = OrderedDict()
        for start in range(0, pool, TILE):
            selector = indices.read(TILE * 2)
            assert len(selector) == TILE * 2
            bill["index_bytes"] += len(selector)
            ids = np.frombuffer(selector, dtype="<u2")
            assert (ids < classes).all()
            if cache_entries is None:
                rows = table[ids]
            else:
                records = []
                for key in ids:
                    key = int(key)
                    word = cache.get(key)
                    if word is None:
                        protos.seek(key * PAIR_BYTES)
                        word = protos.read(PAIR_BYTES)
                        assert len(word) == PAIR_BYTES
                        bill["prototype_bytes"] += len(word)
                        bill["prototype_reads"] += 1
                        cache[key] = word
                        if len(cache) > cache_entries:
                            cache.popitem(last=False)
                    else:
                        cache.move_to_end(key)
                    records.append(word)
                rows = np.frombuffer(b"".join(records), dtype="<u2").reshape(TILE, 2, GROUPS, DIM)
            positions = np.arange(start, start + TILE)
            yield rotate(rows[:, 0], positions), rows[:, 1]
        for start in range(pool, n, TILE):
            count = min(TILE, n-start)
            raw = tail.read(count * PAIR_BYTES)
            assert len(raw) == count * PAIR_BYTES
            bill["raw_tail_bytes"] += len(raw)
            x = np.frombuffer(raw, dtype="<u2").reshape(count, 2, GROUPS, DIM)
            yield x[:, 0], x[:, 1]
    bill["read_bytes"] = sum(bill[field] for field in ("header_bytes", "prototype_bytes", "index_bytes", "raw_tail_bytes"))
    bill["resident_prototype_payload_bytes"] = PAIR_BYTES*min(classes, cache_entries or classes)
    bill["tile_rows"] = TILE
    bill["explicit_tile_workspace_reservation_bytes"] = 2**21


def raw_tiles(key, value, n):
    for start in range(0, n, TILE):
        span = slice(start, min(start + TILE, n))
        yield key[span], value[span]


def attention(query, tiles):
    """Same FP64 chronological stable-block softmax for both physical operands."""
    q = unpack(query).astype(np.float64).reshape(GROUPS, Q_PER_GROUP, DIM)
    maximum = np.full((GROUPS, Q_PER_GROUP), -np.inf)
    den = np.zeros_like(maximum)
    num = np.zeros_like(q)
    for key, value in tiles:
        k = np.ascontiguousarray(unpack(key).transpose(1, 0, 2), dtype=np.float64)
        v = np.ascontiguousarray(unpack(value).transpose(1, 0, 2), dtype=np.float64)
        scores = (q @ k.transpose(0, 2, 1)) * SCALE
        new_maximum = np.maximum(maximum, scores.max(axis=-1))
        prior = np.exp(maximum - new_maximum)
        weights = np.exp(scores - new_maximum[..., None])
        den = prior * den + weights.sum(axis=-1)
        num = prior[..., None] * num + weights @ v
        maximum = new_maximum
    return num / den[..., None]


def operand_hashes(tiles):
    k_digest, v_digest = sha256(), sha256()
    for key, value in tiles:
        k_digest.update(key.tobytes())
        v_digest.update(value.tobytes())
    return dict(k=k_digest.hexdigest(),v=v_digest.hexdigest())


def read_json_gzip(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def packed_keys(fmt, prompt, n, pool, key):
    packed = [fmt.get((prompt, group, pool)) for group in range(GROUPS)]
    if not all(packed):
        from check_mass_formats import verified_layouts
        packed = [verified_layouts(key[:pool, group]) for group in range(GROUPS)]
    sealed = {name:sum(group[name]["packed"] for group in packed) for name in ("original", "first_seal", "deflate")}
    return {name:bytes_read + (n-pool)*KEY_BYTES for name,bytes_read in sealed.items()}


def replay(args):
    manifest = json.loads(args.manifest.read_bytes())
    manifest_hash = hash_path(args.manifest)
    fmt = {}
    if args.formats:
        encoded = read_json_gzip(args.formats)
        assert encoded.get("manifest_sha256", encoded.get("sha256", {}).get("manifest")) == manifest_hash
        fmt = {(row["prompt"], row["group"], row["pool"]):row["layouts"]
               for row in encoded["layouts"] if row["layer"] == 0}
    comparators = {}
    if args.comparators:
        cmp = read_json_gzip(args.comparators)
        assert cmp["manifest_sha256"] == manifest_hash and cmp["formats_sha256"] == hash_path(args.formats)
        comparators = {(row["prompt"], row["position"], row["group"]):row for row in cmp["rows"] if row["layer"] == 0}
    report = dict(manifest_sha256=manifest_hash, source_sha256=hash_path(Path(__file__)),
                  source_value_codec_sha256=hash_path(Path(__file__).with_name("coded_values.py")),
                  rotation_source_sha256=hash_path(Path(__file__).with_name("physical.py")),
                  projection_source_sha256=hash_path(Path(__file__).with_name("generate.py")),
                  numpy=np.__version__, traces={})
    args.output.mkdir()
    for row in manifest["prompts"]:
        prompt = row["id"]
        capture = args.capture / prompt
        token_path = capture / "token_ids.npy"
        if "token_file_sha256" in row:
            assert hash_path(token_path) == row["token_file_sha256"]
        tokens = np.load(token_path, allow_pickle=False)
        assert tokens.dtype == np.dtype("<u4")
        assert digest(tokens) == row["token_ids_sha256_le_u32"]
        poses = row["query_positions"]
        pool = (poses[0] + 1 - 64) // LINE * LINE
        n = len(tokens)
        assert n == poses[-1] + 1
        projected = args.projected / f"{prompt}-pre-rope.npz"
        root = args.output / prompt
        with np.load(projected, allow_pickle=False) as arrays:
            build = write_store(root, tokens, arrays["key"], arrays["value"], pool)
        del tokens

        # Validate reproduction using the manifest hashes before opening the oracle.
        expected = row["operand_sha256_le_u16"]["0"]
        cold_receipt, lru_receipt = {}, {}
        manifest_kv = {name:expected[name] for name in ("k","v")}
        assert operand_hashes(cold_tiles(root,n,cold_receipt)) == manifest_kv
        assert operand_hashes(cold_tiles(root,n,lru_receipt,CACHE_ENTRIES)) == manifest_kv
        assert cold_receipt["index_bytes"] == lru_receipt["index_bytes"] == align(pool*2)
        assert cold_receipt["raw_tail_bytes"] == lru_receipt["raw_tail_bytes"] == (n-pool)*PAIR_BYTES

        layer_path = capture / "layer_00.npz"
        assert hash_path(layer_path) == row["layer_file_sha256"][layer_path.name]
        with np.load(layer_path, allow_pickle=False) as archive:
            query, key, value = archive["q"], archive["k"], archive["v"]
            np.testing.assert_array_equal(archive["query_positions"], poses)
        assert all(digest(data)==expected[name] for name,data in zip(("q","k","v"),(query,key,value)))
        code = [pack_values(root / f"baseline-v{g}.bin", value[:pool,g]) for g in range(GROUPS)]
        keys_full = packed_keys(fmt, prompt, n, pool, key)
        coded_sealed = sum(part["file_bytes"] for part in code)
        calls = []
        first_snapshot = None
        for offset in manifest["primary_offsets"]:
            p = poses[offset]
            use = p + 1
            read = {}
            measured = attention(query[offset], cold_tiles(root,use,read))
            oracle = attention(query[offset], raw_tiles(key,value,use))
            assert measured.tobytes() == oracle.tobytes()
            if offset in (manifest["primary_offsets"][0], manifest["primary_offsets"][-1]):
                lru = {}
                bounded = attention(query[offset], cold_tiles(root,use,lru,CACHE_ENTRIES))
                assert bounded.tobytes() == oracle.tobytes()
                assert lru["prototype_reads"] == lru_receipt["prototype_reads"]
            if offset == manifest["primary_offsets"][0]:
                # A reader with a cut-back physical file cannot consume later appends.
                with TemporaryDirectory(dir=args.output) as temporary:
                    snapshot = Path(temporary)
                    for filename in ("header.bin", "indices.bin", "prototypes.bin"):
                        os.link(root / filename, snapshot / filename)
                    with (root / "tail.bin").open("rb", buffering=0) as stream:
                        prefix = stream.read((use-pool)*PAIR_BYTES)
                    assert len(prefix) == (use-pool)*PAIR_BYTES
                    (snapshot / "tail.bin").write_bytes(prefix)
                    reproduced = attention(query[offset], cold_tiles(snapshot,use,{}))
                    assert reproduced.tobytes() == oracle.tobytes()
                    first_snapshot = dict(rows=use, raw_tail_bytes=len(prefix),
                                          output_sha256_le_f64=digest(reproduced.astype("<f8")))
            kbytes = {name:v - (n-use)*KEY_BYTES for name,v in keys_full.items()}
            packed_raw = {name:v + KEY_BYTES*use for name,v in kbytes.items()}
            v_coded = coded_sealed + KEY_BYTES*(use-pool)
            packed_coded = {name:v + v_coded for name,v in kbytes.items()}
            if comparators:
                cmp = [comparators[prompt,p,g] for g in range(GROUPS)]
                assert all(c["coded_pool"] == pool for c in cmp)
                assert all(c["code_widths"] == code[g]["widths"] for g,c in enumerate(cmp))
                assert sum(c["packed_exact_key"] for c in cmp) == kbytes["deflate"]
                assert sum(c["value_code"] for c in cmp) == v_coded
                assert sum(c["coded_total"] for c in cmp) == packed_coded["deflate"]
            bounded_bytes = lru_receipt["read_bytes"] - (n-use)*PAIR_BYTES
            assert read["read_bytes"] == cold_receipt["read_bytes"] - (n-use)*PAIR_BYTES
            calls.append(dict(position=p, n=use, offset=offset, output_sha256_le_f64=digest(measured.astype("<f8")),
                              cold_joint_exact_bytes=read["read_bytes"],
                              bounded_joint_exact_bytes=bounded_bytes,
                              dense_bf16_bytes=PAIR_BYTES*use,
                              full_packed_key_bytes=kbytes, full_packed_key_raw_values_bytes=packed_raw,
                              full_packed_key_coded_values_bytes=packed_coded, coded_value_bytes=v_coded,
                              joint_ratio_to_deflate_raw=read["read_bytes"]/packed_raw["deflate"],
                              joint_ratio_to_deflate_coded=read["read_bytes"]/packed_coded["deflate"],
                              bounded_ratio_to_deflate_coded=bounded_bytes/packed_coded["deflate"]))
        case = dict(workload=row["workload"], n=n, pool=pool, hashes=manifest_kv,
                    exact_word_pairs=n*GROUPS*DIM, append=build, cold_read_full=cold_receipt,
                    bounded_read_full=lru_receipt, coded_value_files=code,
                    reconstruction=dict(rows=pool, ids_per_row=1, projection_bytes_per_class=PAIR_BYTES,
                                        phase_fp32_multiply=pool*(DIM//2), fp32_sin=pool*(DIM//2), fp32_cos=pool*(DIM//2),
                                        bf16_multiply=pool*(2*GROUPS*DIM), bf16_add=pool*(GROUPS*DIM)),
                    first_query_pruned_snapshot=first_snapshot, calls=calls)
        report["traces"][prompt] = case
        (args.output / "joint-results.json").write_text(json.dumps(report,indent=2)+"\n")
        print(prompt, len(calls), "calls and both operands exact", "full", cold_receipt["read_bytes"],
              "lru", lru_receipt["read_bytes"], "coded comparator", calls[-1]["full_packed_key_coded_values_bytes"]["deflate"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest","capture","projected","output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--formats", type=Path)
    parser.add_argument("--comparators", type=Path)
    replay(parser.parse_args())
