"""Independent audit of frozen K+V store and BF16 arithmetic; imports no author code."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
import heapq
import json
import math
from pathlib import Path
import struct

import numpy as np


def digest(a):
    return sha256(a.tobytes()).hexdigest()


def raw(a):
    return (a.astype("<u4") << 16).view("<f4").astype(np.float64)


def bf16_round(x):
    # Quantize to the nearest BF16 grid point with ties to even. This does
    # not depend on FP32 bit add-and-discard or on a BF16 operation kernel.
    _, exp = np.frexp(x)
    grid = np.maximum(exp - 8, -133)
    y = np.ldexp(np.rint(np.ldexp(x, -grid)), grid)
    return (y.astype("<f4").view("<u4") >> 16).astype("<u2")


def rotated(words, start=0, intermediate=True):
    index = np.float32(1.0) / np.float32(1000000) ** (np.arange(64, dtype=np.float32) / 64)
    pos = np.arange(start, start + len(words), dtype=np.float32)
    angles = pos[:, None] * index[None, :]
    a = raw(words[:, :, :64])
    b = raw(words[:, :, 64:])
    cos = raw(bf16_round(np.cos(angles)))[:, None, :]
    sin = raw(bf16_round(np.sin(angles)))[:, None, :]
    terms = [a * cos, -b * sin, b * cos, a * sin]
    if intermediate:
        terms = [raw(bf16_round(t)) for t in terms]
    return np.concatenate((bf16_round(terms[0] + terms[1]), bf16_round(terms[2] + terms[3])), axis=-1)


def nearest_rank(xs, rate=.95):
    return sorted(xs)[math.ceil(rate * len(xs)) - 1]


def padded(x):
    return (x + 127) // 128 * 128


def chronological_classes(tokens, key, val, pool):
    lookup = {}
    heads = []
    ids = np.empty(pool, dtype="<u2")
    for p in range(pool):
        symbol = (int(tokens[p]), key[p].tobytes(), val[p].tobytes())
        existing = lookup.get(symbol, -1)
        if existing < 0:
            existing = lookup[symbol] = len(heads)
            heads.append(p)
        ids[p] = existing
    return ids, np.asarray(heads)


def lru_misses(data, capacity=256):
    resident = {}
    order = []
    misses = 0
    for pos, word in enumerate(map(int, data)):
        if word not in resident:
            misses += 1
            if len(resident) == capacity:
                while order:
                    previous, old = heapq.heappop(order)
                    if resident.get(old) == previous:
                        del resident[old]
                        break
        resident[word] = pos
        heapq.heappush(order, (pos, word))
    return misses


def independent_attention(qbits, kbits, vbits):
    # Exact same chronology and max-shift convention, with a fully independent
    # implementation operating directly on the pinned oracle operands.
    g = raw(qbits).reshape((2, 6, 128))
    n = len(kbits)
    bump = np.full((2, 6), -np.inf)
    norm = np.zeros((2, 6))
    sums = np.zeros((2, 6, 128))
    for p in range(0, n, 128):
        k = raw(kbits[p:p+128]).swapaxes(0, 1).copy()
        v = raw(vbits[p:p+128]).swapaxes(0, 1).copy()
        products = np.matmul(g, np.swapaxes(k, 1, 2)) * (128 ** -0.5)
        new_bump = np.maximum(bump, np.max(products, axis=2))
        reuse = np.exp(bump - new_bump)
        exp = np.exp(products - new_bump[:, :, None])
        sums = reuse[:, :, None] * sums + np.matmul(exp, v)
        norm = reuse * norm + np.sum(exp, axis=2)
        bump = new_bump
    return sums / norm[:, :, None]


def baseline_wire(path, expected):
    with path.open("rb") as source:
        magic, n, d, page_width = struct.unpack("<8sQQQ", source.read(32))
        assert (magic, n, d, page_width) == (b"MIXEDVL1", len(expected), 128, 128)
        directory = struct.unpack("<" + "Q" * (n // 128 + 1), source.read(8 * (n // 128 + 1)))
        header = padded(source.tell())
        assert not any(source.read(header - source.tell()))
        assert directory[0] == 0
        assert path.stat().st_size == header + directory[-1]
        counts = Counter()
        largest_error = 0.
        widths = (4, 6, 8, 16)
        for base, blank, index in zip(directory, directory[1:], range(0, n, 128)):
            tile = source.read(blank - base)
            assert len(tile) == blank - base
            cursor = 32
            for row in range(128):
                bits = widths[(tile[row // 4] >> (2 * (row % 4))) & 3]
                counts[str(bits)] += 1
                if bits == 16:
                    hold = np.frombuffer(tile, "<u2", count=128, offset=cursor)
                    assert np.array_equal(hold, expected[index + row])
                else:
                    scale = struct.unpack_from("<f", tile, cursor)[0]
                    encoded = np.frombuffer(tile, "u1", count=bits * 16, offset=cursor+4)
                    wire = np.unpackbits(encoded, bitorder="little").reshape(128, bits)
                    code = wire @ (2 ** np.arange(bits))
                    sign = 1 << (bits - 1)
                    reconstructed = ((code ^ sign) - sign) * scale
                    true = raw(expected[index + row])
                    norm = np.linalg.norm(true)
                    err = np.linalg.norm(reconstructed - true)
                    if norm:
                        largest_error = max(largest_error, err / norm)
                        assert err / norm <= .045
                    else:
                        assert err == 0
                cursor += 16 * bits + (4 if bits < 16 else 0)
            assert len(tile) == padded(cursor) and not any(tile[cursor:])
    return dict(file_bytes=path.stat().st_size, widths={str(w): counts[str(w)] for w in widths},
                metadata_bytes=header), largest_error


def replay(args):
    manifest = json.loads(args.manifest.read_text())
    frozen = json.loads((args.store / "joint-results.json").read_text())
    assert sha256(args.manifest.read_bytes()).hexdigest() == frozen["manifest_sha256"]
    key_book = {}
    if args.formats:
        with gzip.open(args.formats, "rt") as stream:
            fmt = json.load(stream)
        assert fmt.get("manifest_sha256", fmt.get("sha256", {}).get("manifest")) == frozen["manifest_sha256"]
        for r in fmt["layouts"]:
            if r["layer"] == 0:
                key_book[r["prompt"], r["group"], r["pool"]] = r["layouts"]
    report = {}
    for row in manifest["prompts"]:
        prompt = row["id"]
        n = row["query_positions"][-1] + 1
        pool = ((row["query_positions"][0] + 1 - 64) // 128) * 128
        token_file = args.capture / prompt / "token_ids.npy"
        tokens = np.load(token_file)
        assert len(tokens) == n and tokens.dtype == np.dtype("<u4")
        assert digest(tokens) == row["token_ids_sha256_le_u32"]
        with np.load(args.projected / f"{prompt}-pre-rope.npz") as generated:
            k0, v0 = generated["key"], generated["value"]
        wire = args.store / prompt
        receipt = frozen["traces"][prompt]
        header = (wire / "header.bin").read_bytes()
        magic, sealed, entries, width = struct.unpack_from("<8sIII", header)
        assert (magic, sealed, width, len(header)) == (b"JOINTKV2", pool, 1024, 128)
        assert not any(header[20:])
        ids, first = chronological_classes(tokens, k0, v0, pool)
        assert entries == len(first)
        id_wire = (wire / "indices.bin").read_bytes()
        assert (len(id_wire), id_wire[:2*pool]) == (padded(2*pool), ids.tobytes())
        assert not any(id_wire[2*pool:])
        book_wire = (wire / "tokens.bin").read_bytes()
        assert (len(book_wire), book_wire[:4*entries]) == (padded(4*entries), tokens[first].tobytes())
        assert not any(book_wire[4*entries:])
        d = np.fromfile(wire / "prototypes.bin", dtype="<u2").reshape(entries, 2, 2, 128)
        np.testing.assert_array_equal(d[:, 0], k0[first])
        np.testing.assert_array_equal(d[:, 1], v0[first])
        tail = np.fromfile(wire / "tail.bin", dtype="<u2").reshape(n-pool, 2, 2, 128)
        np.testing.assert_array_equal(tail[:, 0], rotated(k0[pool:], pool))
        np.testing.assert_array_equal(tail[:, 1], v0[pool:])
        recovered_k = np.concatenate([rotated(d[ids[s:s+2048], 0], s) for s in range(0, pool, 2048)] + [tail[:,0]])
        recovered_v = np.concatenate((d[ids, 1], tail[:,1]))
        assert len(recovered_k) == n == len(recovered_v)
        assert digest(recovered_k) == row["operand_sha256_le_u16"]["0"]["k"]
        assert digest(recovered_v) == row["operand_sha256_le_u16"]["0"]["v"]
        replay_files = {f:(wire / f).stat().st_size for f in ("header.bin","indices.bin","tokens.bin","prototypes.bin","tail.bin")}
        assert replay_files == receipt["append"]["aligned_file_writes"]
        assert sum(replay_files.values()) == receipt["append"]["total_file_writes"]
        assert receipt["append"]["intern_key_bytes"] == 1028 * pool
        misses = lru_misses(ids)
        assert misses == receipt["bounded_read_full"]["prototype_reads"]
        assert entries * 1024 == receipt["cold_read_full"]["resident_prototype_payload_bytes"]
        assert min(entries, 256) * 1024 == receipt["bounded_read_full"]["resident_prototype_payload_bytes"]
        oracle = args.capture / prompt / "layer_00.npz"
        assert sha256(oracle.read_bytes()).hexdigest() == row["layer_file_sha256"]["layer_00.npz"]
        with np.load(oracle) as orig:
            q, k, v, p = orig["q"], orig["k"], orig["v"], orig["query_positions"]
        assert digest(q) == row["operand_sha256_le_u16"]["0"]["q"]
        np.testing.assert_array_equal(p, row["query_positions"])
        np.testing.assert_array_equal(recovered_k, k)
        np.testing.assert_array_equal(recovered_v, v)
        errors = []
        for g in (0, 1):
            info, err = baseline_wire(wire / f"baseline-v{g}.bin", v[:pool,g])
            assert info == receipt["coded_value_files"][g]
            errors.append(err)
        packed = {}
        if len(key_book) and all((prompt, g, pool) in key_book for g in (0, 1)):
            packed = {codec: sum(key_book[prompt, g, pool][codec]["packed"] for g in (0,1))
                      for codec in ("original", "first_seal", "deflate")}
        expected_attention = []
        for off, rc in zip(manifest["primary_offsets"], receipt["calls"], strict=True):
            pos = int(p[off])
            used = pos + 1
            assert (rc["position"], rc["n"], rc["offset"]) == (pos, used, off)
            cold = 128 + 2 * pool + 1024 * (entries + used - pool)
            bounded = 128 + 2 * pool + 1024 * (misses + used - pool)
            assert cold == rc["cold_joint_exact_bytes"]
            assert bounded == rc["bounded_joint_exact_bytes"]
            vbytes = sum(part["file_bytes"] for part in receipt["coded_value_files"]) + 512 * (used-pool)
            assert vbytes == rc["coded_value_bytes"]
            for codec in ("original", "first_seal", "deflate"):
                kbytes = rc["full_packed_key_bytes"][codec]
                if packed:
                    assert kbytes == packed[codec] + 512 * (used - pool)
                assert kbytes + 512 * used == rc["full_packed_key_raw_values_bytes"][codec]
                assert kbytes + vbytes == rc["full_packed_key_coded_values_bytes"][codec]
            assert rc["dense_bf16_bytes"] == used * 1024
            assert rc["joint_ratio_to_deflate_coded"] == cold / rc["full_packed_key_coded_values_bytes"]["deflate"]
            assert rc["bounded_ratio_to_deflate_coded"] == bounded / rc["full_packed_key_coded_values_bytes"]["deflate"]
            control_out = independent_attention(q[off], k[:used], v[:used])
            expected_attention.append(digest(control_out.astype("<f8")) == rc["output_sha256_le_f64"])
        assert all(expected_attention)
        first_offset = manifest["primary_offsets"][0]
        first_use = int(p[first_offset]) + 1
        with (wire / "tail.bin").open("rb") as source:
            prefix = source.read((first_use - pool) * 1024)
        short_tail = np.frombuffer(prefix, "<u2").reshape(first_use-pool, 2, 2, 128)
        pruned_k = np.concatenate((recovered_k[:pool], short_tail[:,0]))
        pruned_v = np.concatenate((recovered_v[:pool], short_tail[:,1]))
        snap = independent_attention(q[first_offset], pruned_k, pruned_v)
        assert receipt["first_query_pruned_snapshot"] == dict(
            rows=first_use, raw_tail_bytes=len(prefix), output_sha256_le_f64=digest(snap.astype("<f8")))
        first_at = {}
        first_rows = np.array([first_at.setdefault(int(token), i) for i, token in enumerate(tokens)])
        variant_k = np.nonzero((k0[first_rows] != k0).any(axis=(1,2)))[0]
        variant_v = np.nonzero((v0[first_rows] != v0).any(axis=(1,2)))[0]
        wrong_first_key = []
        if len(variant_k):
            for pos in variant_k:
                template = rotated(k0[first_rows[pos]:first_rows[pos]+1], pos)[0]
                for head, lane in np.argwhere(template != k[pos]):
                    wrong_first_key.append([int(pos), int(tokens[pos]), int(first_rows[pos]), int(head), int(lane),
                                            f"{int(template[head, lane]):04x}", f"{int(k[pos, head, lane]):04x}"])
        one_round = rotated(k0[:4], intermediate=False)
        pos, head, lane = map(int, np.argwhere(one_round != k[:4])[0])
        ablated_round_example = [pos, int(tokens[pos]), head, lane, f"{int(one_round[pos,head,lane]):04x}", f"{int(k[pos,head,lane]):04x}"]
        report[prompt] = dict(n=n, sealed_pool=pool, actual_prefill=row["prefill_length"], classes=entries,
                              exact_kv_words=2*k.size, lru_misses=misses, packed_key_receipt=bool(packed),
                              exact_attention_calls=len(expected_attention), value_codec_max_row_relative_error=max(errors),
                              pre_rope_k_first_seen_failures=variant_k.tolist(), v_first_seen_failures=variant_v.tolist(),
                              first_token_post_rope_failures=wrong_first_key, ablated_round_example=ablated_round_example)
        print(prompt, entries, misses, len(expected_attention), len(variant_k), len(variant_v), flush=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "capture", "projected", "store", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--formats", type=Path)
    replay(parser.parse_args())
