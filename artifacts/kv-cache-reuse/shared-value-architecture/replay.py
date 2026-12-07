"""Exact value aliasing in a two-consumer architecture fixture."""
import argparse
from collections import OrderedDict
import gzip
import hashlib
import json
from pathlib import Path
import struct
from tempfile import TemporaryDirectory

import numpy as np

from joint_v2 import CACHE_ENTRIES, TILE, attention, raw_tiles
from physical import DIM, LINE, align
from replay_leaf_width import read_operands


VALUE_BYTES = 2 * DIM
LAYERS = (13, 27)


def file_sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def construct(root, values, pool):
    codes = np.empty(pool, dtype="<u2")
    classes = {}
    with (root / "prototypes").open("wb") as destination:
        for i, value in enumerate(values[:pool]):
            words = value.tobytes()
            if words not in classes:
                if len(classes) >= 2**16:
                    raise ValueError("the alias table exceeds its 16-bit IDs")
                classes[words] = len(classes)
                destination.write(words)
            codes[i] = classes[words]
    header = struct.pack("<II", pool, len(classes)).ljust(LINE, b"\0")
    (root / "metadata").write_bytes(header + codes.tobytes().ljust(align(codes.nbytes), b"\0"))
    (root / "tail").write_bytes(values[pool:].tobytes())
    return len(classes)


def lookup(root, keys, local_values, bill, resident=None, capacity=None):
    cache = OrderedDict()
    with (root / "metadata").open("rb", buffering=0) as metadata, \
         (root / "prototypes").open("rb", buffering=0) as prototypes, \
         (root / "tail").open("rb", buffering=0) as tail:
        pool, classes = struct.unpack_from("<II", metadata.read(LINE))
        table = resident
        bill.update(metadata=LINE+align(2*pool), prototypes=0, tail=0, misses=0)
        if table is None and capacity is None:
            table = np.frombuffer(prototypes.read(classes * VALUE_BYTES), dtype="<u2").reshape(classes, DIM)
            bill["prototypes"] = classes * VALUE_BYTES
        for start in range(0, len(keys), TILE):
            width = min(TILE, len(keys) - start)
            if start < pool:
                ids = np.frombuffer(metadata.read(2 * width), dtype="<u2")
                if table is not None:
                    first = table[ids]
                else:
                    pieces = []
                    for code in ids:
                        code = int(code)
                        if code not in cache:
                            prototypes.seek(code * VALUE_BYTES)
                            cache[code] = prototypes.read(VALUE_BYTES)
                            bill["prototypes"] += VALUE_BYTES
                            bill["misses"] += 1
                            if len(cache) > capacity:
                                cache.popitem(last=False)
                        cache.move_to_end(code)
                        pieces.append(cache[code])
                    first = np.frombuffer(b"".join(pieces), dtype="<u2").reshape(width, DIM)
            else:
                payload = tail.read(width * VALUE_BYTES)
                bill["tail"] += len(payload)
                first = np.frombuffer(payload, dtype="<u2").reshape(width, DIM)
            stop = start + width
            yield keys[start:stop], np.stack((first, local_values[start:stop, 1]), axis=1)


def run(capture, manifest, baseline, work):
    with gzip.open(baseline, "rt") as stream:
        coded = json.load(stream)
    assert coded["manifest_sha256"] == file_sha(manifest)
    coded = {(r["prompt"], r["position"], r["layer"], r["group"]): r for r in coded["rows"]}
    rows = []
    mf = json.loads(manifest.read_bytes())
    for prompt in mf["prompts"]:
        pid = prompt["id"]
        positions = prompt["query_positions"]
        offset = mf["primary_offsets"][-1]
        n = positions[offset] + 1
        pool = (positions[0] + 1 - 64) // TILE * TILE
        hashes = prompt["layer_file_sha256"]
        original = "layer_00.npz"
        _, _, first_values = read_operands(capture, prompt, original, hashes[original])
        aliased_values = first_values[:n, 0].copy()
        root = work / pid
        root.mkdir()
        count = construct(root, aliased_values, pool)
        resident = np.frombuffer((root / "prototypes").read_bytes(), dtype="<u2").reshape(count, DIM)
        # The full-code baseline for the aliased head uses this exact operand.
        alias_coded = coded[pid, n-1, 0, 0]["value_code"]
        calls = []
        for layer in LAYERS:
            name = f"layer_{layer:02}.npz"
            q, k, v = read_operands(capture, prompt, name, hashes[name])
            keys, local_values = k[:n], v[:n]
            dense_v = np.stack((aliased_values, local_values[:, 1]), axis=1)
            reference = attention(q[offset], raw_tiles(keys, dense_v, n))
            common = sum(coded[pid,n-1,layer,g]["packed_exact_key"] for g in (0, 1))
            # The second group uses its original exact BF16 V in both arms.
            common += n * VALUE_BYTES
            arms = {}
            for label, kwargs in (("cold", {}), ("bounded", {"capacity": CACHE_ENTRIES}),
                                  ("resident", {"resident": resident})):
                bill = {}
                result = attention(q[offset], lookup(root, keys, local_values, bill, **kwargs))
                assert result.tobytes() == reference.tobytes(), (pid, layer, label)
                arms[label] = {**bill, "alias_bytes": bill["metadata"]+bill["prototypes"]+bill["tail"]}
            calls.append({"layer": layer, "common_byte_control": common, "arms": arms,
                          "output_sha256_le_f64": hashlib.sha256(reference.astype("<f8").tobytes()).hexdigest()})
        common_bytes = sum(r["common_byte_control"] for r in calls)
        bytes_for = {label: sum(r["common_byte_control"]+r["arms"][label]["alias_bytes"] for r in calls)
                     for label in ("cold", "bounded", "resident")}
        bytes_for["resident"] += resident.nbytes  # Bring the shared table in once.
        rows.append({"prompt": pid, "workload": prompt["workload"], "n": n, "pool": pool,
                     "classes": count, "prototype_residency_bytes": resident.nbytes,
                     "append_writes": {p.name: p.stat().st_size for p in sorted(root.iterdir())},
                     "coded_alias_control": {
                         "cold_read_bytes": common_bytes + len(calls) * alias_coded,
                         "resident_read_bytes": common_bytes + alias_coded,
                         "resident_payload_bytes": alias_coded},
                     "read_bytes": bytes_for, "calls": calls})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("capture", "manifest", "baseline", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as scratch:
        rows = run(args.capture, args.manifest, args.baseline, Path(scratch))
    args.output.write_text(json.dumps({"source_sha256": file_sha(Path(__file__)),
        "manifest_sha256": file_sha(args.manifest), "baseline_sha256": file_sha(args.baseline),
        "fixture": "layer-zero V wired into one group at each of two captured consumers",
        "rows": rows}, indent=2) + "\n")


if __name__ == "__main__":
    main()
