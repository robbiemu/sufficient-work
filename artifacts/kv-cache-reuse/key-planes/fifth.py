"""Replay the same staged key routes on the pinned fifth panel."""
import argparse
import json
from pathlib import Path

import fourth
import key_planes as kp


MANIFEST_SHA256 = "9a19b473459e51d2e44a5476bf21ff7375a3c276f83d9f378b0c29a008c811c6"


def run(args):
    kp.load_modules(args.repo)
    rg = kp.rg
    assert rg.sha(kp.__file__) == fourth.WIRE_SHA256
    manifest_path = args.repo / "artifacts/rekv-solve/directional/resident/fifth/pins/manifest.json"
    assert rg.sha(manifest_path) == MANIFEST_SHA256
    manifest = json.loads(manifest_path.read_bytes())
    preparation = json.loads(args.store_receipt.read_bytes())
    assert preparation["manifest_sha256"] == MANIFEST_SHA256
    offsets = manifest["primary_offsets"]
    out = dict(manifest_sha256=MANIFEST_SHA256, native_store_receipt_sha256=rg.sha(args.store_receipt),
               source_sha256=rg.sha(__file__), key_reader_sha256=rg.sha(kp.__file__),
               shared_replay_sha256=rg.sha(fourth.__file__), policy=fourth.METHOD, offsets=offsets, histories=[])
    for row in manifest["prompts"]:
        m, ids, bank, tail, q, k, v, hashes = rg.load_inputs(args.repo, row, args.captures, args.stores)
        receipt = preparation["prompts"][row["id"]]
        assert all(receipt["store_sha256"][name] == digest for name, digest in hashes.items())
        assert receipt["post_rope_sha256"] == row["operand_sha256_le_u16"]["0"]["k"]
        assert receipt["native_capture_sha256"] == row["layer_file_sha256"]["layer_00.npz"]
        ids_wire = kp.packed.Packed(ids[:, None])
        inputs = (args, row, offsets, m, ids_wire, bank, tail, q, k, v, False)
        left, left_format = fourth.replay_group(0, *inputs)
        right, right_format = fourth.replay_group(1, *inputs)
        formats = [left_format, right_format]
        id_cost = ids_wire.bill()
        writes = {name: fourth.publication(formats, id_cost, name == "full") for name in ("full", "staged")}
        source = {name: (args.stores / row["id"] / name).stat().st_size
                  for name in ("header.bin", "indices.bin", "prototypes.bin")}
        calls = []
        for off in offsets:
            n = row["query_positions"][off] + 1
            full = fourth.whole_layer([left[off]["full"], right[off]["full"]], id_cost)
            staged = fourth.whole_layer([left[off]["full"], right[off][fourth.METHOD]], id_cost)
            calls.append(dict(offset=off, n=n, dense_bytes=1024*n, full=full, staged=staged))
        out["histories"].append(dict(id=row["id"], workload=row["workload"], pool=m, store_sha256=hashes,
                                     operand_sha256=row["operand_sha256_le_u16"]["0"], key_and_value_formats=formats,
                                     source_read=source, publication_writes=writes, calls=calls))
        rg.write(args.output, out)
        print(row["id"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "captures", "stores", "store_receipt", "output", "mass_out"):
        p.add_argument(name, type=Path)
    run(p.parse_args())
