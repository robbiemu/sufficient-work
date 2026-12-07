"""Summarize independently recosted panels and retain individual nonwinning calls."""
import gzip
import hashlib
import json

from settings import WORK,PACKET
from ledger import nr


def read(path):
    raw=path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix==".gz" else raw)


def main():
    checks={}
    for panel in ("dev","fourth","fifth"):
        base=read(WORK/(panel+"-ledger.json"))
        orig_path=(PACKET/"development.json.gz" if panel=="dev" else WORK/(panel+".json.gz"))
        result={"key_receipt_sha256":hashlib.sha256(orig_path.read_bytes()).hexdigest(),"legacy":{}}
        for workload in ("all","pg19","ruler"):
            rows=[r for r in base["calls"] if workload in ("all",r["workload"])]
            result["legacy"][workload]=dict(calls=len(rows),wins=sum(r["d"]<0 for r in rows),
                ties=sum(r["d"]==0 for r in rows),paired_p95_pp=nr([r["pp"] for r in rows],.95))
        result["legacy_nonwins"]=[{k:r[k] for k in ("id","off","d","pp","k_save","v_extra")} for r in base["calls"] if r["d"]>=0]
        if panel!="dev":
            path=WORK/f"planes-centered-{panel}.json.gz"
            composed=read(WORK/f"{panel}-composed-audit.json")
            rs=[(h["id"],c) for h in read(path)["histories"] for c in h["calls"]]
            result["centered_receipt_sha256"]=hashlib.sha256(path.read_bytes()).hexdigest()
            result["centered"]={}
            for w,d in composed["stats"].items():
                comp=d["best_exact"]
                result["centered"][w]={k:comp[k] for k in ("calls","wins","ties","paired_p95_pp","candidate_p95_pct","control_p95_pct")}
                result["centered"][w].update({k:d[k] for k in ("maximum_bound","maximum_observed","cold_first_wins",
                    "cold_first_delta_bytes","lifetime_wins","lifetime_delta_bytes")})
            result["centered_nonwins"]=composed["nonwins"]
            result["exact_centered_cheaper"]=sum(c["methods"]["full"]["layer_bytes"]<c["old_full"] for _,c in rs)
            result["exact_legacy_cheaper"]=sum(c["methods"]["full"]["layer_bytes"]>c["old_full"] for _,c in rs)
            keyrows={(t["id"],t["off"]):t for t in base["calls"]}
            def gap(pair):
                _,c=pair
                return c["methods"]["staged"]["layer_bytes"]-min(c["methods"]["full"]["layer_bytes"],c["old_full"])
            i,closest=max(rs,key=gap)
            d=gap((i,closest))
            k=keyrows[i,closest["offset"]]["k_save"]
            result["least_centered_saving"]=dict(id=i,off=closest["offset"],staged_minus_exact_bytes=d,key_saving=k,extra_values=d+k)
        checks[panel]=result
    (WORK/"audit-findings.json").write_text(json.dumps(checks,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":main()
