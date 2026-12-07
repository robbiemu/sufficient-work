"""Reprice the cold cache formats and paired calls without NumPy or the captures."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path


def load(path):
    with gzip.open(path,"rt") as stream:
        return json.load(stream)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def align(n):
    return 128*((int(n)+127)//128)


def nr(x,p=.95):
    return sorted(x)[math.ceil(p*len(x))-1]


def shares(pairs):
    return dict(p50=nr(pairs,.5),p95=nr(pairs),minimum=min(pairs),maximum=max(pairs))


def compare(rows,key,reference,denom):
    candidate=[r[key] for r in rows]
    control=[r[reference] for r in rows]
    d=[r[denom] for r in rows]
    paired=[100*(x-y)/dd for x,y,dd in zip(candidate,control,d)]
    return dict(calls=len(rows),candidate_p95_percent=nr([100*x/dd for x,dd in zip(candidate,d)]),
        comparator_p95_percent=nr([100*x/dd for x,dd in zip(control,d)]),paired_p95_pp=nr(paired),
        paired_p95_bytes=nr([x-y for x,y in zip(candidate,control)]),wins=sum(x<y for x,y in zip(candidate,control)),
        ties=sum(x==y for x,y in zip(candidate,control)),saved_bytes=sum(control)-sum(candidate))


def storage(history,kind):
    layouts=[history["layouts"][str(i)][kind] for i in range(2)]
    red=layouts[0]
    assert red["position_storage"]==align(2*history["pool"])
    assert red["directory_bytes"]==layouts[1]["directory_bytes"]
    fields=dict(common_header=128,region_directory=red["directory_bytes"],position_postings=red["position_storage"])
    for key in ("flags_bytes","grid","code_bytes","bulk_keys","fallback_eligible_keys","all_values"):
        fields[key]=sum(g[key] for g in layouts)
    return fields


def summarize_set(data):
    aggregate={}
    clocks=[]
    cohorts={}
    spot=[]
    for h in data["histories"]:
        hd=h["id"];wl=h["workload"];ctx=h["context"];c0=h["calls"][0]
        full=dict(common_header=128,chronological_ids=c0["complete_ids"],keys=c0["complete_keys"],values=c0["complete_values"])
        kinds=["singletons","near_pairs"]
        stores={k:storage(h,k) for k in kinds}
        full_size=sum(full.values())
        source_reads=128+align(2*h["pool"])+1024*h["classes"]
        # Prefix-only transcode. All readers point at the same exact raw suffix.
        life=dict(id=hd,classes=h["classes"],pool=h["pool"],calls=len(h["calls"]),complete_store=full,
                  shared_builder_source=dict(header=128,chronological_ids=align(2*h["pool"]),
                                             original_joint_prototypes=1024*h["classes"]),
                  original_source_read=source_reads,complete_publication_write=full_size,
                  actual_post_rope_pass_bytes_if_read_from_capture=512*h["pool"],methods={})
        for k in kinds:
            saved=sum(c["complete_compressed_bytes"]-c["methods"][k]["layer_bytes"] for c in h["calls"])
            published=sum(stores[k].values());extra=published-full_size
            life["methods"][k]=dict(publication=stores[k],publication_write=published,extra_publication=extra,
                measured_query_savings=saved,net_if_regenerated_from_resident_prototypes=saved-extra,
                net_if_native_postrope_reread=saved-extra-512*h["pool"])
        clocks.append(life)
        for c in h["calls"]:
            dense=c["dense_bf16_bytes"]
            flat=dict(dense=dense,complete=c["complete_compressed_bytes"],cold_joint=c["cold_joint_bytes"])
            for k in kinds:
                arm=c["methods"][k]
                b=arm["groups"]
                assert all(z["group_bytes"]==sum(z["components"].values()) for z in b)
                assert all(z["fallback"] or max(z["bound"])<=.05 for z in b)
                assert all(all(a<=t+1e-13 for a,t in zip(g["observed_later"],g["bound"])) for g in b)
                shared=b[0]["components"]["header"]+b[0]["components"]["region_directory"]
                total=sum(z["group_bytes"]-z["components"]["position_lines"] for z in b)-shared+128*arm["shared_position_lines"]
                assert total==arm["layer_bytes"]
                assert c["tail"]==1024*(c["n"]-h["pool"])
                flat[k]=total
                for group,g in enumerate(b):
                    bits=int.from_bytes(bytes.fromhex(g["closed_mask_lsb_hex"]),"little")
                    assert bits.bit_count()+g["opened_regions"]==g["regions"]
                    assert g["closed_rows"]+g["opened_exact_rows"]==h["pool"]
                    if k=="singletons":assert g["closed_multirow_regions"]==0
                    flat[f"{k}_group{group}"]=g["group_bytes"]
                if k=="near_pairs":
                    flat["pairs"]=sum(z["closed_multirow_regions"] for z in b)
                    flat["closed_rows"]=sum(z["closed_rows"] for z in b)
                    flat["max_pair_mass"]=max(max(z["ordinary_unread_pair_mass"]) for z in b)
                    flat["max_mass"]=max(max(z["ordinary_unread_mass"]) for z in b)
                    flat["max_bound"]=max(max(z["bound"]) for z in b)
                    flat["max_observed"]=max(max(z["observed_later"]) for z in b)
                    flat["fallback_groups"]=sum(z["fallback"] for z in b)
                    spot.append((flat["max_pair_mass"],hd,c["offset"],flat["pairs"],flat["max_mass"],
                                 total,c["methods"]["singletons"]["layer_bytes"],c["complete_compressed_bytes"]))
            flat["group_dense"]=dense//2
            for name in (wl,f"{wl}-{ctx}"):
                cohorts.setdefault(name,[]).append(flat)
    for name,cohort in cohorts.items():
        costs={k:compare(cohort,"near_pairs",k,"dense") for k in ("complete","cold_joint","singletons")}
        costs["per_group_against_singletons"]=[compare(cohort,f"near_pairs_group{i}",f"singletons_group{i}","group_dense") for i in range(2)]
        costs.update({k:shares([r[k] for r in cohort]) for k in ("pairs","closed_rows","max_pair_mass","max_mass","max_bound","max_observed")})
        costs["fallback_groups"]=sum(r["fallback_groups"] for r in cohort)
        aggregate[name]=costs
    return dict(cohorts=aggregate,lifetime=clocks,largest_pair_mass_example=max(spot))


def oracle_compare(oracle,dev):
    lookup={(h["id"],c["offset"]):c for h in dev["histories"] for c in h["calls"]}
    obs={}
    for h in oracle["histories"]:
        for c in h["calls"]:
            d=lookup[h["id"],c["offset"]]
            assert c["n"]==d["n"] and c["paid_cold_joint_bytes"]==d["cold_joint_bytes"]
            for layout,methods in c["layouts"].items():
                for label,rec in methods.items():
                    b=rec["groups"]
                    row=dict(candidate=rec["layer_bytes"],raw_paid=d["cold_joint_bytes"],
                        complete=d["complete_compressed_bytes"],singles=d["methods"]["singletons"]["layer_bytes"],
                        dense=c["exact_dense_bytes"],closed_multi=[g["closed_multirow_rows"] for g in b],
                        closed_rows=[g["closed_rows"] for g in b],budget=d["methods"]["singletons"]["layer_bytes"]-c["exact_tail_bytes"],
                        closed_mass=max(max(g["ordinary_unread_mass"]) for g in b))
                    for category in (h["workload"],f'{h["workload"]}-{h["context"]}'):
                        obs.setdefault((category,layout,label),[]).append(row)
    out={}
    for (category,lbl,kind),cohort in obs.items():
        entry=dict(vs_original=compare(cohort,"candidate","raw_paid","dense"),
                   vs_complete_compressed=compare(cohort,"candidate","complete","dense"),
                   vs_singletons=compare(cohort,"candidate","singles","dense"))
        for key in ("closed_rows","closed_multi"):
            entry[key]=shares([z for r in cohort for z in r[key]])
        entry["saturated_oracle_headroom_vs_singletons_bytes"]=shares([r["budget"] for r in cohort])
        entry["max_ordinary_mass"]=max(r["closed_mass"] for r in cohort)
        out.setdefault(category,{}).setdefault(lbl,{})[kind]=entry
    return out


def main(args):
    dev=load(args.development);testing=load(args.transfer);ora=load(args.oracle)
    assert not({h["id"] for h in dev["histories"]}&{h["id"] for h in testing["histories"]})
    for data in (dev,testing):
        assert data["pair_span"]==128 and data["pair_groups"]==[1]
    receipt=dict(evidence_sha256={p.name:sha(p) for p in (args.oracle,args.development,args.transfer)},
        development=summarize_set(dev),transfer=summarize_set(testing),oracle=oracle_compare(ora,dev))
    args.output.write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ("oracle","development","transfer","output"):
        parser.add_argument(n,type=Path)
    main(parser.parse_args())

