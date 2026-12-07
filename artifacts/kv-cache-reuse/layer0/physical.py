"""Physical layer-zero BF16 key dictionary and read-dependency replay."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np

LINE = 128
GROUPS = 2
DIM = 128
KEY_BYTES = GROUPS * DIM * 2
THETA = 1_000_000.0
MAGIC = b"PREROPK1"
HEADER = struct.Struct("<8sIII")
HALF_WIDTH = DIM // 2


def align(size):
    return (size + LINE - 1) // LINE * LINE


def digest(array):
    return sha256(array.tobytes()).hexdigest()


def hash_path(path):
    h = sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def unpack(words):
    return (words.astype(np.uint32) << 16).view(np.float32)


def round_bf16(words):
    bits = words.view(np.uint32)
    return ((bits + 0x7FFF + ((bits >> 16) & 1)) >> 16).astype("<u2")


def rotate(words, positions, round_products=True):
    """Match QwenAttentionInputs: BF16 factors, products, and output."""
    exponents = np.arange(0, DIM, 2, dtype=np.float32) / DIM
    inv_freq = np.float32(1.0) / np.float32(THETA) ** exponents
    phase = positions.astype(np.float32)[:, None] * inv_freq
    cos = unpack(round_bf16(np.cos(phase)))[:, None]
    sin = unpack(round_bf16(np.sin(phase)))[:, None]
    left, right = np.split(unpack(words), 2, axis=-1)
    cosine_terms = left * cos, right * cos
    sine_terms = -right * sin, left * sin
    if round_products:
        cosine_terms = tuple(unpack(round_bf16(term)) for term in cosine_terms)
        sine_terms = tuple(unpack(round_bf16(term)) for term in sine_terms)
    lower = round_bf16(cosine_terms[0] + sine_terms[0])
    upper = round_bf16(cosine_terms[1] + sine_terms[1])
    return np.concatenate((lower, upper), axis=-1)


def write_store(root, tokens, projected, kind):
    """Write chronological assignments without observing captured post-RoPE K."""
    root.mkdir()
    classes = {}
    n = len(tokens)
    changed_token_words = 0
    seen_ids = set()
    indices = np.empty(n, dtype="<u2")
    with (root / "keys.bin").open("wb") as keys, (root / "indices.bin").open("wb") as ids, (root / "tokens.bin").open("wb") as tokenbook:
        for start in range(0, n, 371):
            stop = min(n, start + 371)
            for p in range(start, stop):
                token = int(tokens[p])
                word = projected[p].tobytes()
                lookup = (token, word) if kind == "variants" else token
                if lookup not in classes:
                    classes[lookup] = len(classes)
                    assert len(classes) <= 65536
                    keys.write(word)
                    tokenbook.write(struct.pack("<I", token))
                    changed_token_words += token in seen_ids
                    seen_ids.add(token)
                indices[p] = classes[lookup]
            ids.write(indices[start:stop].tobytes())
        ids.write(bytes(align(ids.tell()) - ids.tell()))
        tokenbook.write(bytes(align(tokenbook.tell()) - tokenbook.tell()))
    header = HEADER.pack(MAGIC, n, len(classes), KEY_BYTES)
    (root / "header.bin").write_bytes(header.ljust(LINE, b"\0"))
    return dict(classes=len(classes), token_variants=changed_token_words,
                metadata_bytes=LINE + align(n * 2) + align(len(classes) * 4),
                dictionary_bytes=len(classes) * KEY_BYTES,
                header_bytes=LINE, index_bytes=align(n * 2),
                write_only_tokenbook_bytes=align(len(classes) * 4))


def runs(indices):
    if len(indices):
        cuts = np.flatnonzero(np.diff(indices) > 1) + 1
        for run in np.split(indices, cuts):
            yield int(run[0]), int(run[-1]) + 1


def read_store(root, positions=None, group=None, round_products=True):
    """Read only physical header, requested index lines, and requested class rows."""
    raw = (root / "header.bin").read_bytes()
    assert len(raw) == LINE
    magic, n, total_classes, width = HEADER.unpack_from(raw)
    assert magic == MAGIC and width == KEY_BYTES
    if positions is None:
        positions = np.arange(n)
    assert positions.ndim == 1 and np.all((positions >= 0) & (positions < n))
    assert group is None or group in range(GROUPS)

    index_positions = positions // (LINE // 2)
    index_lines = np.unique(index_positions)
    lines = {}
    with (root / "indices.bin").open("rb") as table:
        for start, stop in runs(index_lines):
            table.seek(start * LINE)
            block = table.read((stop - start) * LINE)
            assert len(block) == (stop - start) * LINE
            for line in range(start, stop):
                offset = (line - start) * LINE
                lines[line] = block[offset:offset + LINE]
    words = np.frombuffer(b"".join(lines[i] for i in index_lines), dtype="<u2").reshape(-1, LINE // 2)
    row_ids = words[np.searchsorted(index_lines, index_positions), positions % (LINE // 2)]
    assert (row_ids < total_classes).all()
    classes, inverse = np.unique(row_ids, return_inverse=True)
    keep_groups = GROUPS if group is None else 1
    dict_bytes = keep_groups * DIM * 2
    chunks = []
    with (root / "keys.bin").open("rb") as stream:
        if group is None:
            for start, stop in runs(classes):
                stream.seek(start * KEY_BYTES)
                chunks.append(stream.read((stop - start) * KEY_BYTES))
                assert len(chunks[-1]) == (stop - start) * KEY_BYTES
        else:
            for word in classes:
                stream.seek(int(word) * KEY_BYTES + group * DIM * 2)
                chunks.append(stream.read(dict_bytes))
                assert len(chunks[-1]) == dict_bytes
    unique_words = np.frombuffer(b"".join(chunks), dtype="<u2").reshape(-1, keep_groups, DIM)
    out = np.empty((len(positions), keep_groups, DIM), dtype="<u2")
    for start in range(0, len(positions), 1024):
        span = slice(start, start + 1024)
        out[span] = rotate(unique_words[inverse[span]], positions[span], round_products)
    traffic = dict(header_bytes=LINE, index_bytes=LINE * len(index_lines),
                   dictionary_bytes=dict_bytes * len(classes), classes=len(classes))
    traffic["total_bytes"] = traffic["header_bytes"] + traffic["index_bytes"] + traffic["dictionary_bytes"]
    return out, traffic


def errors(result, expected, tokens):
    mismatch = result != expected
    diff = np.argwhere(mismatch)
    result_stat = dict(words=len(diff), rows=int(mismatch.any(axis=(1,2)).sum()))
    if len(diff):
        row, head, lane = map(int, diff[0])
        result_stat["first"] = dict(position=row, token_id=int(tokens[row]), head=head, coordinate=lane,
                                    obtained=f"{int(result[row, head, lane]):04x}",
                                    expected=f"{int(expected[row, head, lane]):04x}")
    return result_stat


def exact_packed(layouts, prompt, pool, n):
    pairs = [row for row in layouts if (row["prompt"], row["layer"], row["pool"]) == (prompt, 0, pool)]
    assert len(pairs) == GROUPS and {row["group"] for row in pairs} == {0, 1}
    return {name:sum(row["layouts"][name]["packed"] for row in pairs)+(n-pool)*KEY_BYTES
            for name in ("original", "first_seal", "deflate")}


def main(args):
    manifest = json.loads(args.manifest.read_bytes())
    with gzip.open(args.formats, "rt") as stream:
        formats = json.load(stream)
    assert formats["manifest_sha256"] == hash_path(args.manifest)
    out = {}
    for row in manifest["prompts"]:
        prompt = row["id"]
        path = args.capture / prompt
        token_path = path / "token_ids.npy"
        assert hash_path(token_path) == row["token_file_sha256"]
        tokens = np.load(token_path, allow_pickle=False)
        assert digest(tokens) == row["token_ids_sha256_le_u32"]
        with np.load(args.work / f"{prompt}-pre-rope.npz", allow_pickle=False) as replay:
            projected = replay["key"]
        n = len(tokens)
        root = args.work / f"{prompt}-store"
        first_root = args.work / f"{prompt}-first-store"
        metadata = write_store(root, tokens, projected, "variants")
        write_store(first_root, tokens, projected, "first")
        del projected
        ledger_bytes = metadata["metadata_bytes"] + metadata["dictionary_bytes"]
        file_sizes = {file.name:file.stat().st_size for file in root.iterdir()}
        assert sum(file_sizes.values()) == ledger_bytes

        # The standalone decoder reads no checkpoint, token IDs, or capture arrays.
        reconstructed, traffic = read_store(root)
        first, _ = read_store(first_root)
        one_rounding, _ = read_store(root, round_products=False)
        assert traffic["total_bytes"] + metadata["write_only_tokenbook_bytes"] == ledger_bytes
        n_by_position = int(row["query_positions"][-1]) + 1
        assert n == n_by_position
        pool = (n - 64) // 128 * 128
        pooled, pooled_io = read_store(root, np.arange(pool))
        exact_token_pool_bytes = pooled_io["total_bytes"] + (n - pool) * KEY_BYTES
        packed = exact_packed(formats["layouts"], prompt, pool, n)
        # Out-of-order and repeated requests test position and selected-head decoding.
        sample = np.concatenate((np.array([0, n-1, pool, 0]), np.random.default_rng(71).choice(n, 257, replace=False)))
        sampled, sampled_io = read_store(root, sample, group=1)

        oracle = path / "layer_00.npz"
        assert hash_path(oracle) == row["layer_file_sha256"][oracle.name]
        with np.load(oracle, allow_pickle=False) as arrays:
            expected = arrays["k"]
        assert digest(expected) == row["operand_sha256_le_u16"]["0"]["k"]
        assert digest(reconstructed) == row["operand_sha256_le_u16"]["0"]["k"]
        np.testing.assert_array_equal(pooled, expected[:pool])
        np.testing.assert_array_equal(sampled[:, 0], expected[sample, 1])
        out[prompt] = dict(rows=n, prefill=row["prefill_length"], pool=pool,
                           exact_roundtrip_words=reconstructed.size, exact_sha256=digest(reconstructed),
                           first_seen_token_control=errors(first, expected, tokens),
                           single_rounding_control=errors(one_rounding, expected, tokens),
                           full_read=traffic, sampled_group1_read=sampled_io,
                           matched_pool_with_raw_tail_bytes=exact_token_pool_bytes,
                           matched_pool_exact_packed_bytes=packed,
                           selected_store_file_writes=ledger_bytes, store_files=file_sizes,
                           stage=metadata, dense_bf16_bytes=n * KEY_BYTES,
                           storage_ratio_to_deflated_packed=exact_token_pool_bytes/packed["deflate"],
                           storage_ratio_to_prior_exact_packed=exact_token_pool_bytes/packed["original"],
                           arithmetic=dict(positional_angle_multiply=HALF_WIDTH*n, f32_sin=HALF_WIDTH*n,
                                           f32_cos=HALF_WIDTH*n, bf16_multiply=2*GROUPS*DIM*n, bf16_add=GROUPS*DIM*n))
        print(prompt, json.dumps(out[prompt], separators=(",", ":")), flush=True)
        (args.work / "physical-results.json").write_text(json.dumps(out, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "capture", "formats", "work"):
        parser.add_argument(name, type=Path)
    main(parser.parse_args())
