"""Check the ordinary-mass extension against the fixed paid-reader ablation."""
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys


def case_paths(directory):
    return sorted(p for p in directory.glob("*.json") if p.name!="run.json")


def load(path):
    return json.loads(path.read_bytes())


def verify(directory, previous=None):
    cards={"histories":0,"layer_invocations":0,"warm_queries":0,"closed_tiles":0,"mass_heads":0,
           "fallbacks":0,"phase_counts":Counter(),"max_mass_upper":0.}
    for path in case_paths(directory):
        current=load(path)
        a=current["rows"]
        old=load(previous/path.name)["rows"] if previous is not None else None
        if old is not None:
            assert len(a)==len(old)
        for ix,row in enumerate(a):
            paid=row["paid"]
            assert paid["bytes"]==sum(paid["bill"].values())
            assert paid["bound_max"]<=.05 and paid["observed_max"] <= paid["bound_max"]
            assert paid["fallback"]==False
            cards["fallbacks"]+=int(paid["fallback"])
            if row["group"]==0:
                assert paid["bytes"]==row["static_bytes"] and paid["used_static"]
                assert not paid["closed_pages"] and not any(paid["missed_mass_upper"])
                continue
            cards["layer_invocations"]+=1
            cards["phase_counts"][row["phase"]]+=1
            if old is not None:
                was=old[ix]
                assert tuple(row[k] for k in ("offset","group","rows","sealed","phase","static_bytes","base_mask_sha256"))==tuple(
                    was[k] for k in ("offset","group","rows","sealed","phase","static_bytes","base_mask_sha256")
                )
                assert all(paid[k]==v for k,v in was["paid"].items()), (path,row["offset"])
            if row["phase"]!="warm":
                assert paid["closed_pages"]==0 and not any(paid["missed_mass_upper"])
                continue
            assert not paid["used_static"]
            cards["warm_queries"]+=1
            cards["closed_tiles"]+=paid["closed_pages"]
            assert row["static_key_bytes"]-paid["bill"]["key_read"]==paid["key_avoided"]
            assert all(0 <= a <= b <= .025 for a,b in zip(paid["ignored_mass"],paid["missed_mass_upper"]))
            for upper,L,U in zip(paid["missed_mass_upper"],paid["open_shifted_mass_lower"],paid["closed_shifted_mass_upper"]):
                l,u=Fraction(L),Fraction(U)
                assert l>0 and Fraction(upper)>=u/(l+u)
                cards["mass_heads"]+=1
                cards["max_mass_upper"]=max(cards["max_mass_upper"],upper)
        cards["histories"]+=1
    return cards


def main():
    folder = Path(sys.argv[1])
    out={
        "original_panel":verify(folder/"mass-full",folder/"route4-full"),
        "transfer_panel":verify(folder/"mass-transfer"),
    }
    (folder/"mass-extension-check.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
