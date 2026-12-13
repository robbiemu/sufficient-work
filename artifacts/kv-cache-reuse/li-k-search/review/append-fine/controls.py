"""Regenerate the pre-existing seven-way full-key encodes and audit each full-key source/issuer bill."""
import argparse
from pathlib import Path
import sys

import streams
from streams import CAP_DIGEST, HERE, LAYERS, POSITIONS, PREVIOUS, read, write
from charges import FULL, KINDS, control_cold

sys.path.insert(0, str(PREVIOUS))
import backing


def run(layer):
    # This is deliberately the previous independent review codec implementation.
    fresh = backing.run(layer, CAP_DIGEST)
    archived = read(PREVIOUS/f"backing-{layer:02}.json")
    assert fresh == archived
    choices = [r["winner"] for r in fresh["blocks"]]
    complete = [r["whole_prefix_seven"]["winner"] for r in fresh["calls"]]
    assert len(fresh["blocks"]) == 128 and len(complete) == len(POSITIONS)
    decision = read(PREVIOUS/f"decisions-{layer:02}.json")
    ports = read(PREVIOUS/f"isolation-{layer:02}.json")
    paid = []
    for j,pos in enumerate(POSITIONS):
        b = fresh["calls"][j]
        assert ports["calls"][j]["position"] == pos
        for kind in KINDS:
            controls = control_cold(fresh,decision,j,kind)
            full = decision["calls"][j]["controls"][kind]["full"]
            for label in ("append_complete_blocks","append_frozen_pool"):
                old = next(r for r in ports["calls"][j]["controls"] if (r["method"],r["criterion"]) == (label,kind))
                assert old["key_sha256"] == b[label]["decoded_K_sha256"]
                assert old["cold_K_sources"] == b[label]["sources"]
                assert old["cold_B"] == sum(controls[label].values())
                assert (old["V_IDs"],old["paid_V_rows"]) == (full["V_IDs"],full["V_rows"])
                assert old["norm_B"] == full["norm_B"]
                assert [h["FP32_sha256"] for h in old["heads"]] == [h["FP32_sha256"] for h in full["heads"]]
                assert [h["retained_ID_order_sha256"] for h in old["heads"]] == [h["order"] for h in full["heads"]]
            assert sum(controls["raw_K"].values()) == full["cold_B"]
            assert full["K_B"] == (pos+1)*256
            for h in full["heads"]:
                assert h["dense_omitted"] <= h["unopened_upper"]
                assert kind != KINDS[0] or 39*h["dense_omitted"] <= h["retained_floor"]
                assert kind != KINDS[1] or h["dense_RMS_upper_x1e8"] <= 5_000_000
            paid.append({"position":pos,"criterion":kind,"five_cold_B":{m:sum(controls[m].values()) for m in FULL},
                         "decoded_K_sha256":b["native_prefix"]["decoded_sha256"],"V_IDs":full["V_IDs"],
                         "paid_V_B":full["V_B"], "norm_B":full["norm_B"],"heads":[
                             {"order":h["order"],"FP32_sha256":h["FP32_sha256"]} for h in full["heads"]]})
    return {"layer":layer,"capture":CAP_DIGEST,"prior_rebuilt_receipt_sha256":streams.file_hash(PREVIOUS/f"backing-{layer:02}.json"),
            "strict_original_K_roundtrips":{"seven_per_block":7*len(choices),"seven_per_whole_prefix":7*len(complete),
                                           "whole_prefix_native":len(POSITIONS),"two_append_archives_each_prefix":2*len(POSITIONS)},
            "separate_published_global_fine_prefixes_rebuilt":len(fresh["fine_snapshots"]),
            "reconciled_prior_isolated_V_issuers_and_current_cold_bills":paid}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("layer",type=int,choices=LAYERS)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.layer))
