"""Reprice the paired receipts, including every fallback. Standard library only."""
from argparse import ArgumentParser
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
E = ROOT/"evidence"
OLD = ROOT.parent/"dyadic/evidence"
CASES = [f"{name}-{n}" for name in ("pg19", "ruler") for n in (16384, 32768, 65536)]+["nested"]
SMALL = ("pg19-16384", "ruler-16384", "nested")


def read(path):
    return json.loads(path.read_bytes())


def lines(path):
    return [json.loads(x) for x in gzip.decompress(path.read_bytes()).splitlines()]


def align(x):
    return 128*((x+127)//128)


def p95(xs):
    xs = sorted(xs)
    return xs[(95*len(xs)+99)//100-1]


def prices(rows):
    names = ("old", "old_priced", "joint", "bits", "source", "priced", "split", "priced_norm", "split_norm")
    return dict(calls=len(rows), dense=sum(1-r["issued"] for r in rows),
                skipped_calls=sum(r["skipped"] > 0 for r in rows),
                checks=sum(r["checks"] for r in rows), guard_max=max(r["guard"] for r in rows),
                error_max=max(r["error"] for r in rows), observed_unread_max=max(r["unread"] for r in rows),
                wins=sum(r["priced"] < r["split"] for r in rows),
                ties=sum(r["priced"] == r["split"] for r in rows),
                joint_wins=sum(r["joint"] < r["split"] for r in rows),
                p95={key: p95(r[key] for r in rows) for key in names},
                total={key: sum(r[key] for r in rows) for key in names},
                fallback_priced_norm_B=sum(r["priced_norm"] for r in rows if not r["issued"]),
                fallback_split_norm_B=sum(r["split_norm"] for r in rows if not r["issued"]))


def one(b, d, s=None, grant=None):
    assert (b["nominal"], b["offset"], b["visible"], b["issued"], b["output_sha256"]) == \
           (d["nominal"], d["offset"], d["visible"], d["issued"], d["output_sha256"])
    assert b["joint_B"]+align(d["deferred_bits"]//8) == d["deferred_joint_B"]
    assert b["norm_B"] == b["split_norm_B"] == 128 and b["guard"] <= .05
    assert b["visible"] < 16384 if s else b["visible"] >= 16384
    if s:
        assert b["offset"] == grant["offset"] == s["offset"]
        assert b["output_sha256"] == grant["output"] == s["output"]
        assert b["mark_sha256"] == grant["tape"] == s["tape"]
        assert b["issued"] == grant["issued"] == s["issued"]
        assert b["split_joint_B"] == grant["split"] == s["split"]
        assert b["guard"] == s["guard"] and b["reached"] == s["checks"]
        assert b["V_B"] == b["split_V_B"] == s["values"] and b["norm_B"] == s["norm"]
        for key in ("K_rows", "V_rows", "code_2_rows", "code_2_lines"):
            assert d["address_sha256"][key] == s["addressed"][key]
        a = grant["cases"]
        assert a["frozen"][:5] == [b[k] for k in ("proposals", "prefix_1_B", "prefix_2_B", "raw_K_B", "joint_B")]
        assert a["ideal"][0] <= a["oracle"][0] <= a["frozen"][0] <= a["unit"][0] == b["pool"]-1
        assert all(price[4] == b["coarse_B"]+sum(price[1:4])+b["V_B"] for price in a.values())
        pages, rem = divmod(b["pool"], 128)
        assert rem == 0
        assert s["k"] == dict(shared_bank=33024, descriptor=128, rails=512*pages, balls=align(4*pages),
                              prefix_1=32*b["pool"], prefix_2=b["prefix_2_B"], raw_keys=b["raw_K_B"])
        assert a["unit"][1:4] == [s["k"][k] for k in ("prefix_1", "prefix_2", "raw_keys")]
        assert s["joint"] == sum(s["k"].values())+b["V_B"]
        assert s["joint"]+2688+align(16*b["regions"]) == a["unit"][4]
        joint, bits, priced, skipped = s["joint"], s["bits"], s["priced"], 0
    else:
        joint, bits, priced, skipped = b["joint_B"], d["deferred_bits"], d["deferred_joint_B"], b["skipped"]
    assert bits % 64 == 0 and joint+align(bits//8) == priced
    return dict(offset=b["offset"], nominal=b["nominal"], issued=b["issued"], skipped=skipped,
                guard=b["guard"], checks=b["reached"], error=b["error"], unread=b["missed_mass_observed"],
                old=b["joint_B"], old_priced=d["deferred_joint_B"], joint=joint, bits=bits,
                source=priced-joint, priced=priced, split=b["split_joint_B"],
                priced_norm=priced+b["norm_B"], split_norm=b["split_joint_B"]+b["split_norm_B"])


def summarize():
    life = read(OLD/"walk/summary.json")["lifecycle"]
    prior = read(OLD/"source/summary.json")["lifecycle"]
    new = dict(oracle={}, windows={}, histories={}, lifecycle={}, short_hashes={}, fallbacks=[])
    allrows = []
    for case in CASES:
        n = 1152 if case == "nested" else 384
        base = lines(OLD/f"walk/{case}-0-{n}.jsonl.gz")
        paid = []
        for t in range(0, n, 384):
            paid.extend(lines(OLD/f"source/{case}-source-{t}-{t+384}.jsonl.gz"))
        assert len(base) == len(paid) == n
        if case in SMALL:
            files = [E/k/(case+".jsonl.gz") for k in ("short", "oracle")]
            short, control = map(lines, files)
            assert len(control) == len(short) == 384
            for f in files:
                new["short_hashes"][f.relative_to(E).as_posix()] = hashlib.sha256(gzip.decompress(f.read_bytes())).hexdigest()
            grant = {}
            for method in ("frozen", "oracle", "unit", "ideal"):
                joint = [c["cases"][method][4] for c in control]
                grant[method] = dict(joint_p95=p95(joint), joint_B=sum(joint),
                                     wins=sum(t < c["split"] for t, c in zip(joint, control)))
            new["oracle"][case] = grant
        rows = []
        for i, (b, d) in enumerate(zip(base, paid)):
            assert b["offset"] == i % 384
            r = one(b, d, short[i], control[i]) if case in SMALL and i < 384 else one(b, d)
            rows.append(r)
            if not r["issued"]:
                new["fallbacks"].append(dict(case=case, offset=r["offset"], nominal=r["nominal"], reason=b["reason"],
                                             priced_norm=r["priced_norm"], split_norm=r["split_norm"]))
        for t in range(0, n, 384):
            tag = case if case != "nested" else f"nested-{rows[t]['nominal']}"
            w = new["windows"][tag] = prices(rows[t:t+384])
            assert w["p95"]["priced"] < w["p95"]["split"]
        new["histories"][case] = stats = prices(rows)
        if case != "nested":
            allrows.extend(rows)
        ledger = life[case]
        assert stats["total"]["split_norm"] == ledger["split_query_incl_norm_B"]
        assert stats["total"]["old_priced"]+128*n+ledger["writer_fused_B"] == prior[case]["deferred_B"]
        x = new["lifecycle"][case] = {k: ledger[k] for k in ("seals", "cold_visible", "appended_after_cold",
                "dyadic_resident_B", "split_resident_B", "writer_fused_B", "writer_unfused_B",
                "split_writer_fused_B", "split_writer_unfused_B", "split_fused_B", "split_unfused_B")}
        for mode in ("fused", "unfused"):
            x[mode+"_B"] = stats["total"]["priced_norm"]+ledger["writer_"+mode+"_B"]
            x[mode+"_saving_B"] = x["split_"+mode+"_B"]-x[mode+"_B"]
        assert x["fused_saving_B"] > 0
    new["histories"]["six_separate"] = prices(allrows)
    new["lifecycle"]["six_separate"] = {k: sum(new["lifecycle"][case][k] for case in CASES[:-1])
                                       for k in x if not k.endswith("resident_B")}
    return new


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", type=Path)
    a = ap.parse_args()
    result = summarize()
    if a.write:
        a.write.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False)+"\n")
    else:
        assert result == read(E/"summary.json")
    for key, r in result["windows"].items():
        print(key, *(r["p95"][k] for k in ("old_priced", "joint", "priced", "split")), r["wins"], r["dense"])
    for key, r in result["lifecycle"].items():
        print(key, r["fused_B"], r["split_fused_B"], r["fused_saving_B"], r["unfused_saving_B"])
