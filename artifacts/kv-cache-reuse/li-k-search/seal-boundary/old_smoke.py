"""Check the new adapters on one already-sealed two-head call; never reads the continuation."""
import argparse
import csv
from pathlib import Path
import tempfile

import numpy as np

import fine_calls
import full_calls
from schedule import KINDS, METHODS, OLD, OLD_MANIFEST, OLD_POINTS, SEARCH, file_sha, load, save


def run(which):
    layer, pos = 27, 16384
    module = fine_calls if which == "fine" else full_calls
    assert file_sha(OLD/"manifest.json") == OLD_MANIFEST
    archive = OLD/f"layer-{layer:02}.npz"
    assert file_sha(archive) == load(OLD/"manifest.json")["captures"][archive.name]["file_sha256"]
    with np.load(archive,allow_pickle=False) as a:
        data = {k:a[k] for k in a.files}
    module.validate = lambda cap, sha, n: data
    module.NEW, module.POSITIONS = (pos,), OLD_POINTS
    module.timeline = lambda inc: sorted({j*128+64 for j in range(1,128)}
                                         | ({j*128 for j in range(1,129)} if inc else set()) | {pos+1})
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp)
        module.run(OLD,OLD_MANIFEST,layer,dest)
        got = load(dest/f"layer-{layer:02}"/which/"receipt.json")["calls"][0]["decisions"]
        with (SEARCH/"finer-cap"/"calls.csv").open() as stream:
            expected = [r for r in csv.DictReader(stream) if int(r["position"]) == pos and int(r["layer"]) == layer]
        actual = []
        for rec in got:
            r, = [r for r in expected if r["criterion"] == rec["criterion"]]
            assert rec["status"] == "issued", rec
            assert rec["postdecision_gate_and_word_checks"] and rec["cold_B"] == int(r[rec["method"]])
            if which == "fine":
                base = "finer-cap" if rec["method"] == "cap8" else "append-fine"
                before = load(SEARCH/base/"results"/"receipt-27.json")["calls"][2]["decisions"]
                old, = [v for v in before if (v["method"],v["criterion"]) == (rec["method"],rec["criterion"])]
                assert rec["heads"] == old["heads"]
            else:
                before = load(SEARCH/"review"/"append-fine"/"full-issuer-27.json")["calls"]
                old, = [v for v in before if (v["position"],v["criterion"],v["method"]) == (pos,rec["criterion"],rec["method"])]
                assert rec["sources"] == old["bill"]
                for h,o in zip(rec["heads"],old["heads"],strict=True):
                    assert all(h[k] == v for k,v in o.items())
            actual.append({"method":rec["method"],"criterion":rec["criterion"],"cold_B":rec["cold_B"],
                           "FP32":[h["FP32_sha256"] for h in rec["heads"]]})
    return {"historical_manifest_sha256":OLD_MANIFEST,"layer":layer,"position":pos,"decisions":actual}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("part", choices=("fine","full"))
    ap.add_argument("output", type=Path)
    a=ap.parse_args()
    save(a.output,run(a.part))
