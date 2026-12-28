"""Independently recompute mean-screen receipt accounting, from the repository root."""
import gzip
import hashlib
import json
import math
from pathlib import Path
from statistics import median
import struct

if not __debug__:
    raise RuntimeError("enable assertions")
A = Path("artifacts")
D = A / "tc-decision-sprint"
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def load(label):
    return json.loads((D / f"{label}.json").read_text())

pins = json.loads((A / "tc_spark_public_trace_manifest.json").read_text())["files"]
with gzip.open(A / "tc_t_precision_spark.json.gz") as archive:
    old = json.load(archive)["dense"]
for side in ("code", "prose"):
    p = load("t-means-"+side)
    b = load("t-means-counts-"+side)
    f = load("t-final-public_"+side)
    print(side, digest(D / f"t-means-{side}.json"))
    assert p["screen"] == b["unchecked_screen"]
    for k in ("trace", "input_sha256", "classes", "width", "candidates", "query_ids",
              "thresholds", "cutoff_bits32", "numpy", "python"):
        assert p[k] == b[k] == f[k]
    assert p["sources"] == b["sources"]
    assert len(p["sources"]) == 4
    for k,v in p["sources"].items():
        assert digest(Path("scripts")/k) == v
    assert p["sources"]["replay_tc_t2_certified.py"] == f["script_sha256"]
    assert p["sources"]["tc_strict_dot.cpp"] == f["kernel_sha256"]
    assert p["lib_sha256"] == b["lib_sha256"] == f["binary_sha256"]
    assert p["trace"] == f"head_public_{side}.npz"
    assert p["input_sha256"] == pins[p["trace"]]["sha256"]
    assert p["cap"] == b["cap"] == 512 and p["query_ids"] == [0,12,24,36]
    assert p["reference_pending"] == f["reference_uncertain"] == 0
    assert p["reference_sha256"] == f["flags_sha256"] == f["methods"]["fp64"]["audit"]["flags_sha256"]
    cuts = [x[1] for x in p["thresholds"]]
    for (a,z),(i,j) in zip(p["thresholds"],p["cutoff_bits32"],strict=True):
        assert a == i == 0 and z > 0 and struct.unpack("<f",struct.pack("<I",j))[0] == z
    historical = [r for r in old["qwen_"+side] if r.get("q")==4 and r.get("offset")==0
                  and r["cut"]==".90" and r["trace"]==p["trace"]]
    assert historical
    accept = [r[1] for r in f["reference_cut_counts"]]
    assert all(r["thresholds"]==cuts and r["accepted_fp64"]==accept for r in historical)
    n,c,d,q = p["candidates"], p["classes"], p["width"],len(cuts)
    assert (n,c,d,q) == (1152,151936,896,4)
    common = p["common_validation_ms"]
    assert math.isfinite(common) and common > 0
    rec = p["positive_only"]
    names = ["dense","probe","pooled","mean"]
    assert set(rec)==set(names) and set(p["screen"])==set(names[1:])
    initial = rec["dense"]["ledger"]
    assert initial["full32_sha256"] == hashlib.sha256(bytes([1])*(q*n)).hexdigest()
    print("accepted",accept,"common validation ms",round(common,3))
    prior = None
    for name in names:
        x = rec[name]
        L = x["ledger"]
        s = p["screen"].get(name)
        mean = int(name=="mean")
        m = s["ids"] if s else 0
        if s:
            assert p["cap"]<=m<=q*(p["cap"]+1)+int(name!="probe")*n
            assert s["omitted"] == c-m
            assert s["mean_rows"] == mean and s["mean_bytes"] == 8*d*mean
            assert s["gathered_bytes"] == 4*d*m
            assert s["payload_bytes"] == L["query_bytes"] == 8*m+4*c+4*d*m+8*q+8*d*mean
            for i in range(2):
                assert s["early_yes"][i]+s["early_no"][i]+s["pending_pairs"][i] == n*q
                labels = sum(a[i] for a in f["reference_cut_counts"])
                assert s["early_yes"][i]<=labels<=n*q-s["early_no"][i]
                assert s["pending_rows"][i]<=s["pending_pairs"][i]<=q*s["pending_rows"][i]
                if prior:
                    assert s["ids"] >= prior["ids"]
                    for key in ("rows","pairs"):
                        before,after=prior["pending_"+key][i],s["pending_"+key][i]
                        assert s["lost_"+key][i] == 0
                        assert before-after == s["new_"+key][i]
            prior = s
        else:
            assert L["query_bytes"]==0
        r = s["pending_rows"][1] if s else n
        wide = f["methods"]["fp32"]["audit"]["pending_rows_by_cut"][1]
        assert L["full32"] == r and L["full64"] == wide
        assert L["full64_sha256"] == initial["full64_sha256"]
        if not wide:
            assert L["full64_sha256"] == hashlib.sha256(b"").hexdigest()
        assert L["exact"] == {"rational":0,"decimal":0}
        assert L["accepts"] == [[i] for i in accept] and L["flags_sha256"] == initial["flags_sha256"]
        assert L["candidate_probes"] == n*m and L["repeated_probes"] == r*m
        assert L["extra_mean_dots"] == n*mean and L["added_vectors"] == (c-m)*mean
        assert L["norm_bytes"] == 8 and L["validation_bytes"] == 8*q*(c+2)
        assert L["row_products"] == n*(m+mean)+c*(r+q+wide)
        assert len(x["samples_ms"]) == 4
        for z in x["samples_ms"]:
            assert all(math.isfinite(t) and t>=0 for t in z.values())
            assert z["wall"] >= z["total"] > 0
            assert abs(z["total"]-sum(z[a] for a in ("norm","validation","build","screen","full32","wide_and_exact"))) < 1e-7
        md={key:median(z[key] for z in x["samples_ms"]) for key in x["samples_ms"][0]}
        assert md == x["medians_ms"]
        print(name,"IDs",m,"full32",r,"full64",wide,"products",L["row_products"],
              "saved",initial["row_products"]-L["row_products"],
              "sec and wall+checks",round(md["total"]/1000,6),round((md["wall"]+common)/1000,6))
    assert p["screen"]["pooled"]["ids"] == p["screen"]["mean"]["ids"]
    assert (rec["pooled"]["ledger"]["full32_sha256"] == rec["mean"]["ledger"]["full32_sha256"]) == (side=="code")
    for left,right in zip(["pooled","mean","probe"],["mean","probe","dense"]):
        assert max(a["total"] for a in rec[left]["samples_ms"]) < min(a["total"] for a in rec[right]["samples_ms"])
    a,b,c=[rec[m]["medians_ms"] for m in ("dense","pooled","mean")]
    print("dense/pooled total and wall+checks",round(a["total"]/b["total"],4),
          round((a["wall"]+common)/(b["wall"]+common),4),"mean minus pooled ms",round(c["total"]-b["total"],4))
