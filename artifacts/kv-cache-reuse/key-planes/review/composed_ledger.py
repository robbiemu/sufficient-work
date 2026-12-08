"""Audit paired centered comparisons from raw class/page masks and native-ledger price checks."""
from fractions import Fraction
import gzip
import hashlib
import json
import statistics
import sys

from ledger import bits,nr
from settings import WORK,CENTERED


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    raw=p.read_bytes()
    return json.loads(gzip.decompress(raw) if p.suffix==".gz" else raw)


def paired(rows,comparison):
    arm=[r["staged_centered"] for r in rows]; base=[r[comparison] for r in rows]
    dense=[r["dense"] for r in rows]
    d=[n-o for n,o in zip(arm,base)]
    to_pct=lambda a: 100*float(nr([Fraction(i,j) for i,j in zip(a,dense)],.95))
    return dict(calls=len(d),wins=sum(x<0 for x in d),ties=sum(x==0 for x in d),
                total_delta_bytes=sum(d),median_delta_bytes=statistics.median(d),p95_delta_bytes=nr(d,.95),
                paired_p95_pp=to_pct(d),candidate_p95_pct=to_pct(arm),control_p95_pct=to_pct(base))


def audit(panel):
    key_path=WORK/(panel+".json.gz");keys=load(key_path)
    vpath=WORK/f"planes-centered-{panel}.json.gz"
    center=load(vpath)
    receipt_path=(CENTERED/f"composed-{panel}-summary.json")
    published=load(receipt_path) if receipt_path.exists() else None
    native=load(WORK/(panel+"-ledger.json"))
    assert center["source_sha256"]==sha(CENTERED/"reprice_planes.py")
    assert sha(CENTERED/"certificate.py")==center["certificate_sha256"]
    assert sha(CENTERED/"replay_joint.py")==center["chooser_sha256"]
    assert center["key_receipt_sha256"]==sha(key_path)
    assert keys["manifest_sha256"]==center["manifest_sha256"]
    if published:
        assert published["key_receipt_sha256"]==sha(key_path)
        assert published["centered_receipt_sha256"]==sha(vpath)
    kh={h["id"]:h for h in keys["histories"]};nh={h["id"]:h for h in native["histories"]}
    calls={(c["id"],c["off"]):c for c in native["calls"]}
    assert list(kh)==[h["id"] for h in center["histories"]]==list(nh)
    rows=[];histories=[];witnesses=[]
    for h in center["histories"]:
        ident=h["id"]; cost=nh[ident]; source=kh[ident]
        assert h["pool"]==source["pool"] and source["store_sha256"]==h["store_sha256"]
        for g in (0,1):
            mp=WORK/(panel+"-masses")/(ident+f"-g{g}.npz")
            assert sha(mp)==h["mass_file_sha256"][g]
        saved={c["offset"]:c for c in source["calls"]}
        assert list(saved)==[c["offset"] for c in h["calls"]]==keys["offsets"]
        per=[]
        for c in h["calls"]:
            per_group={};offset=c["offset"];raw=saved[offset];native_ledger=calls[ident,offset]
            assert c["old_full"]==native_ledger["full"] and c["old_staged"]==native_ledger["stage"]
            priced=c["methods"]
            assert priced["full"]["groups"][0]==priced["staged"]["groups"][0]
            for mode in ("full","staged"):
                receipt=priced[mode]
                expected_member=[]
                for g,group in enumerate(receipt["groups"]):
                    original=raw[mode]["groups"][g]["components"]
                    expected={k:v for k,v in original.items() if k not in ("values","retry_values","retry_keys")}
                    nclass=source["key_and_value_formats"][g]["value_raw"]//256
                    word=bits(group["value_mask"],nclass)
                    assert len(bytes.fromhex(group["value_mask"]))==(nclass+7)//8
                    assert len(word)==group["used_value_classes"]
                    expected["values"]=len(word)*256
                    assert expected==group["components"]
                    assert sum(expected.values())==group["group_bytes"] and not group["fallback"]
                    assert 0<=group["initial_values"]<=len(word)
                    assert group["max_batch"]<=24 and group["rounds"]>=1
                    assert len(group["bound"])==len(group["observed"])==6
                    assert all(0<=x<=y+1e-13 and y<.05 for x,y in zip(group["observed"],group["bound"]))
                    expected_member.append(sum(expected.values()))
                share=128+raw[mode]["groups"][0]["components"]["ids"]
                assert receipt["shared_bytes"]==share
                per_group[mode]=sum(expected_member)-share
                assert per_group[mode]==receipt["layer_bytes"]
            row=dict(id=ident,workload=h["workload"],offset=offset,n=c["n"],dense=1024*c["n"],
                     exact_centered=per_group["full"],staged_centered=per_group["staged"],
                     cheapest_exact=min(per_group["full"],native_ledger["full"]),staged_legacy=native_ledger["stage"],
                     maximum_bound=max(max(g["bound"]) for g in priced["staged"]["groups"]),
                     maximum_observed=max(max(g["observed"]) for g in priced["staged"]["groups"]),
                     unopened_classes=native_ledger["closed"])
            if row["staged_centered"]>=row["cheapest_exact"]:
                delta=row["staged_centered"]-row["cheapest_exact"]
                witnesses.append(dict(id=ident,offset=offset,delta=delta,key_saving=native_ledger["k_save"],
                                      extra_value=native_ledger["k_save"]+delta,
                                      base="centered" if per_group["full"]<=native_ledger["full"] else "legacy"))
            per.append(row);rows.append(row)
        one={"cheapest_exact":cost["publications"][0],"staged_centered":cost["publications"][1]}
        first={name:cost["source"]+pub+per[0][name] for name,pub in one.items()}
        lifetime={name:cost["source"]+pub+cost["tail_append"]+sum(c[name] for c in per) for name,pub in one.items()}
        if published:
            stated=next(y for y in published["histories"] if y["id"]==ident)
            assert (stated["cold_first"],stated["lifetime"])==(first,lifetime)
            assert stated["source_read"]==cost["source"] and stated["exact_tail_append"]==cost["tail_append"]
            for computed,reported in zip(per,stated["calls"],strict=True):
                assert {k:v for k,v in computed.items() if k not in ("id","workload")}==reported
        histories.append(dict(id=ident,workload=h["workload"],cold=first["staged_centered"]-first["cheapest_exact"],
                              life=lifetime["staged_centered"]-lifetime["cheapest_exact"],append=cost["tail_append"]))
    data={}
    for w in ("all","pg19","ruler"):
        chosen=[c for c in rows if w in ("all",c["workload"])]
        hh=[c for c in histories if w in ("all",c["workload"])]
        checks={"matched_centered":paired(chosen,"exact_centered"),"best_exact":paired(chosen,"cheapest_exact"),
                "previous_values":paired(chosen,"staged_legacy")}
        checks.update(maximum_bound=max(x["maximum_bound"] for x in chosen),
                      maximum_observed=max(x["maximum_observed"] for x in chosen),
                      cold_first_delta_bytes=sum(x["cold"] for x in hh),cold_first_wins=sum(x["cold"]<0 for x in hh),
                      lifetime_delta_bytes=sum(x["life"] for x in hh),lifetime_wins=sum(x["life"]<0 for x in hh))
        if published:assert checks==published["panels"][w], (w,checks,published["panels"][w])
        base=checks["best_exact"]
        passed=(2*base["wins"]>base["calls"] and base["paired_p95_pp"]<0 and base["candidate_p95_pct"]<base["control_p95_pct"])
        print(w,"three frozen gates",passed,"paired",base,"cold / lifetime",checks["cold_first_wins"],
              checks["cold_first_delta_bytes"],checks["lifetime_wins"],checks["lifetime_delta_bytes"],flush=True)
        data[w]=checks
    for loss in witnesses:print("non-win",loss,flush=True)
    (WORK/(panel+"-composed-audit.json")).write_text(json.dumps(dict(stats=data,nonwins=witnesses,histories=histories),
                                                                indent=2)+"\n")


if __name__=="__main__":audit(sys.argv[1])
