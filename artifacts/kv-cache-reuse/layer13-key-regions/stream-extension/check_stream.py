"""Audit identical decisions and the serialized scratch differences."""
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys


def read(path):
    return json.loads(path.read_bytes())


def check(new,previous):
    totals=Counter()
    cases={}
    for p in sorted(new.glob("*.json")):
        if p.name=="run.json":
            continue
        expected=read(previous/p.name)
        found=read(p)
        common=("id","workload","context","source")
        assert all(expected[k]==found[k] for k in common)
        assert len(expected["rows"])==len(found["rows"])
        stats=Counter()
        for old,row in zip(expected["rows"],found["rows"]):
            for k in ("offset","group","rows","sealed","phase","static_bytes","base_mask_sha256"):
                assert old[k]==row[k]
            o,a=old["paid"],row["paid"]
            assert a["bytes"]==sum(a["bill"].values())
            assert a["bound_max"]<=.05 and a["observed_max"]<=a["bound_max"]
            assert all(v<=.025 for v in a["missed_mass_upper"])
            assert not a["fallback"]
            if row["group"]==0 or row["phase"]!="warm":
                assert o["bill"]==a["bill"] and o["bytes"]==a["bytes"]
                continue
            stats["warm"]+=1
            assert not a["mass_reopened_pages"]
            c=a["stream_reference_check"]
            for flag in ("same_closures","same_values","same_cut","same_route","bit_identical_output"):
                stats[flag]+=int(c[flag])
                assert c[flag],(p,row["offset"],flag)
            assert a["mask_sha256"]==o["mask_sha256"]
            assert a["closed_mask_hex"]==o["closed_mask_hex"]
            assert c["byte_change"]==a["bytes"]-o["bytes"]<0
            assert a["bill"]["key_read"]==o["bill"]["key_read"]
            assert a["bill"]["value_read"]==o["bill"]["value_read"]
            assert a["bill"]["synopsis_read"]==o["bill"]["synopsis_read"]
            assert a["bill"]["spool_read"]==o["bill"]["spool_read"]
            assert a["bill"]["spool_write"]==o["bill"]["spool_write"]
            stats["saved_scratch_bytes"]+=-c["byte_change"]
            for hi,L,U in zip(a["missed_mass_upper"],a["open_shifted_mass_lower"],a["closed_shifted_mass_upper"]):
                assert Fraction(1,40)>=Fraction(hi)>=Fraction(U)/(Fraction(U)+Fraction(L))
        totals.update(stats)
        cases[found["id"]]=dict(stats)
    assert totals["warm"]>0
    return {"totals":dict(totals),"cases":cases}


def main():
    root=Path(sys.argv[1])
    out={}
    for l in ("full","transfer"):
        out[l]=check(root/("stream-"+l),root/("mass-"+l))
    (root/"stream-extension-check.json").write_text(json.dumps(out,indent=2)+"\n")
    for k,r in out.items():
        print(k,r["totals"])


if __name__=="__main__":
    main()
