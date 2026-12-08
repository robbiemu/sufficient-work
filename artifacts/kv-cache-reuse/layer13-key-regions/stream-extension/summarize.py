"""Paired nearest-rank accounting with the two groups summed before ranking."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path
import sys

from region_screen import nearest95


def fraction95(rows,key):
    return float(nearest95([F(row[key],row["joint_raw_bytes"]) for row in rows]))


def cut_summary(rows, key):
    n=len(rows)
    deltas=[row[key]-row["static"] for row in rows]
    diff=[F(delta,row["joint_raw_bytes"]) for delta,row in zip(deltas,rows)]
    lifetime_delta=defaultdict(int)
    for row,delta in zip(rows,deltas):
        lifetime_delta[row["id"]]+=delta
    return dict(
        invocations=n, wins=sum(delta<0 for delta in deltas),
        ties=sum(delta==0 for delta in deltas), min_delta_B=min(deltas),
        paired_median_delta_B=sorted(deltas)[(n-1)//2],
        paired_p95_delta_B=nearest95(deltas),
        paired_p95_delta_pp=100*float(nearest95(diff)),
        p95_joint_pct=100*fraction95(rows,key),
        sum_B=sum(row[key] for row in rows),
        sum_delta_B=sum(deltas),
        histories_with_lower_charged_sums=sum(delta<0 for delta in lifetime_delta.values()),
        histories=len(lifetime_delta), by_history_delta_B=dict(lifetime_delta),
    )


def one(directory):
    case_paths=sorted(path for path in directory.glob("*.json") if path.name!="run.json")
    output={"configuration":json.loads((directory/"run.json").read_bytes())}
    cells=defaultdict(list)
    group_cells=defaultdict(list)
    example={"winner":None,"loser":None}
    for path in case_paths:
        doc=json.loads(path.read_bytes())
        by_offset=defaultdict(dict)
        for r in doc["rows"]:
            by_offset[r["offset"]][r["group"]]=r
        for offset, both in by_offset.items():
            assert set(both)=={0,1} and both[0]["rows"]==both[1]["rows"]
            group0,group1=both[0],both[1]
            source_rows=[group0,group1]
            main={
                "id":doc["id"],"offset":offset,"phase":group0["phase"],
                "joint_raw_bytes":sum(g["rows"]*512 for g in source_rows),
                "complete":sum(g["complete_bytes"] for g in source_rows),
                "static":sum(g["static_bytes"] for g in source_rows),
                "oracle_key_only":sum(g["static_bytes"]-g["key_saved"] for g in source_rows),
                "oracle_key_spool":sum(g["oracle_bytes"] for g in source_rows),
                "oracle_256B_per_closed":sum(g["oracle_paid_256_byte_per_closed_page_bytes"] for g in source_rows),
            }
            if all("paid" in g for g in source_rows):
                main.update(paid_dispatch=sum(g["paid"]["bytes"] for g in source_rows),
                            ordinary_upper=max(group1["paid"]["missed_mass_upper"]),
                            ordinary_observed=max(group1["paid"]["ignored_mass"]),
                            closed=int(group1["paid"]["closed_pages"]),
                            fallback=bool(group0["paid"]["fallback"] or group1["paid"]["fallback"]),
                            mass_reopened=group1["paid"].get("mass_reopened_pages",0))
                raw_key=sum(g["rows"]*256 for g in source_rows)
                static_key=sum(g["static_key_bytes"] for g in source_rows)
                # Overcharge all static V summary fields on routed warm passes
                # to include every observation used in deciding these K omissions.
                paid_key=group0["static_key_bytes"]
                g1_bill=group1["paid"]["bill"]
                for name in ("key_read","synopsis_read","router_order",
                             "regional_aggregates","regional_priority_and_mask","nominal_mass_tape",
                             "route_sort_tape","streaming_accumulators"):
                    paid_key+=g1_bill.get(name,0)
                if not group1["paid"]["used_static"] or group1["paid"]["fallback"]:
                    paid_key+=g1_bill.get("static_read",0)
                if group1["paid"]["fallback"]:
                    paid_key+=group1["static_key_bytes"]
                main["raw_key_bytes"],main["packed_static_k"],main["paid_key"]=raw_key,static_key,paid_key
                if main["phase"]=="warm":
                    diff=main["paid_dispatch"]-main["static"]
                    for name, comparator in (("winner",lambda a,b:a<b),("loser",lambda a,b:a>b)):
                        if example[name] is None or comparator(diff,example[name]["delta_bytes"]):
                            example[name]={"delta_bytes":diff,"call":main.copy(),"groups":both}
            cells["all"].append(main)
            cells[doc["workload"]].append(main)
            cells[f'{doc["workload"]}/{doc["context"]}'].append(main)
            cells[f'case/{doc["id"]}'].append(main)
            for g in source_rows:
                for label in ("all",doc["workload"],f'{doc["workload"]}/{doc["context"]}'):
                    group_cells[label,g["group"]].append(g)
    modes=["complete","static"]
    if not output["configuration"]["trust_archive"]:
        modes+=["oracle_key_only","oracle_key_spool","oracle_256B_per_closed"]
    if output["configuration"]["paid_bits"] is not None:
        modes+=["paid_dispatch"]
    output["layer_invocations"]={
        label:{
            label2:{mode:cut_summary(take,mode) for mode in modes}
            for label2,take in (("all",rows),("warm",[r for r in rows if r["phase"]=="warm"]))
        } for label,rows in sorted(cells.items())
    }
    output["ordinary_and_key_side"]={}
    for label,rows in sorted(cells.items()):
        warm=[r for r in rows if r["phase"]=="warm"]
        if "ordinary_upper" not in warm[0]:
            continue
        output["ordinary_and_key_side"][label]=dict(
            warm_queries=len(warm), closed_tile_lanes=sum(r["closed"] for r in warm),
            warm_closed_range=[min(r["closed"] for r in warm),max(r["closed"] for r in warm)],
            maximum_ordinary_mass_upper=max(r["ordinary_upper"] for r in warm),
            maximum_ordinary_mass_observed=max(r["ordinary_observed"] for r in warm),
            above_2p5_pct=sum(r["ordinary_upper"]>.025 for r in warm),
            fallbacks=sum(r["fallback"] for r in rows),
            mass_guard_invocations=sum(r["mass_reopened"]>0 for r in rows),
            mass_guard_reopened_pages=sum(r["mass_reopened"] for r in rows),
            key_side_p95_pct={key:100*float(nearest95([F(r[key],r["raw_key_bytes"]) for r in rows]))
                              for key in ("raw_key_bytes","packed_static_k","paid_key")},
            key_side_sum_bytes={key:sum(r[key] for r in rows) for key in ("raw_key_bytes","packed_static_k","paid_key")},
            worst_certified={k:r for k,r in max(warm,key=lambda r:r["ordinary_upper"]).items()},
        )
    output["groups"]={}
    for (label,g), rows in sorted(group_cells.items()):
        data={}
        if not output["configuration"]["trust_archive"]:
            data["oracle_warm_closed_range"]=[
                min(r["closed_pages"] for r in rows if r["phase"]=="warm"),
                max(r["closed_pages"] for r in rows if r["phase"]=="warm"),
            ]
            data["oracle_key_only_saved_B_p50_p95"]=[
                sorted([r["key_saved"] for r in rows])[(len(rows)-1)//2],
                nearest95([r["key_saved"] for r in rows]),
            ]
            data["oracle_max_hidden_mass"]=max(max(r["oracle_closed_mass_by_head"]) for r in rows)
        if output["configuration"]["paid_bits"] is not None:
            warm=[r for r in rows if r["phase"]=="warm"]
            bank=[r["paid"] for r in warm]
            data.update(
                paid_warm_calls=len(warm),
                paid_warm_closed_range=[min(r["closed_pages"] for r in bank),max(r["closed_pages"] for r in bank)],
                paid_warm_wins=sum(r["paid"]["bytes"]<r["static_bytes"] for r in warm),
                paid_warm_fallbacks=sum(r["fallback"] for r in bank),
                paid_max_bound=max(r["paid"]["bound_max"] for r in rows),
                paid_max_observed=max(r["paid"]["observed_max"] for r in rows),
                paid_max_hidden_mass=max(max(r["ignored_mass"]) for r in bank),
                paid_max_missed_mass_upper=max(max(r["missed_mass_upper"]) for r in bank),
                paid_warm_output_heads_above_2p5=sum(v>.025 for r in bank for v in r["missed_mass_upper"]),
                paid_warm_calls_above_2p5=sum(max(r["missed_mass_upper"])>.025 for r in bank),
                paid_source_write_bytes=sum(r["paid"].get("synopsis_write",0) for r in rows),
            )
            for label2,subset in (("all",rows),("warm",warm)):
                data[label2]=dict(
                    static_bytes=sum(r["static_bytes"] for r in subset),
                    paid_bytes=sum(r["paid"]["bytes"] for r in subset),
                    paired_p95_delta_B=nearest95([r["paid"]["bytes"]-r["static_bytes"] for r in subset]),
                    bill={key:sum(r["paid"]["bill"].get(key,0) for r in subset)
                          for key in sorted(set().union(*(r["paid"]["bill"] for r in subset)))},
                )
        output["groups"][f"{label} g{g}"]=data
    if example["winner"] is not None:
        output["examples"]=example
    return output


def main():
    payload=one(Path(sys.argv[1]))
    path=Path(sys.argv[2])
    path.write_text(json.dumps(payload,indent=2)+"\n")
    for label,row in payload["layer_invocations"].items():
        if label.startswith("case/"):
            continue
        for phase in ("all","warm"):
            modes=["oracle_key_spool","paid_dispatch"]
            print(label,phase,"n",row[phase]["static"]["invocations"],end=" ")
            for mode in modes:
                if mode in row[phase]:
                    a=row[phase][mode]
                    print(mode,(a["wins"],round(a["paired_p95_delta_pp"],5),a["sum_delta_B"]),end=" ")
            print("")


if __name__=="__main__":
    main()
