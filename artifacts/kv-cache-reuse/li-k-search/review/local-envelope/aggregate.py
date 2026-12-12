"""Summarize integer comparisons among independently priced, matched development calls."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from common import HERE, LINE, ROW, T, Tickets, decode, dumps, grid, integer_dot, read_layer, tape
from probability import POW_SCALE, weight_bounds


def load(name,layer):
    return json.loads((HERE/f"{name}-{layer:02}.json").read_text())["calls"]


def run():
    calls=[]
    counts={k:0 for k in ("default_lazy_vs_eager_global","default_lazy_vs_eager_packet",
                          "default_lazy_plus_tape_vs_smallest_fourbit","ordinary_vs_eager_global",
                          "ordinary_vs_raw_allK","ordinary_vs_global_allK","ordinary_keyside_vs_rawkey",
                          "ordinary_keyside_vs_globalkey","RMSmass_vs_eager_global","RMSvalue_vs_eager_global",
                          "RMSvalue_vs_raw_allK","RMSvalue_vs_global_allK","categorical_vs_eager_global",
                          "categorical_vs_global_allK","static_RMSvalue_vs_raw_allK")}
    for l in (0,13,27):
        data=read_layer(l)
        sources=[load(z,l) for z in ("packet","nested","adaptive","allkeys","static")]
        for j,(pack,nested,adaptive,allkey,static) in enumerate(zip(*sources)):
            n=pack["rows"]; assert n==nested["rows"]==adaptive["rows"]==allkey["rows"]==static["rows"]
            p=nested["pool"];den=T**4
            oldindex=nested["resident_raw_index_B"]
            packet_delta=pack["occupied_B"]-oldindex
            global_delta=pack["global_full_eager_index_B"]-oldindex
            lazy_n=nested["variants"]["lazy"]["first_levels"][0]["expected_B_over_T4_numerator"]+packet_delta*den
            eager_r=nested["variants"]["eager"]["first_levels"][0]["expected_B_over_T4_numerator"]
            eager_n=eager_r+global_delta*den
            eager_packet_n=eager_r+packet_delta*den
            # Comparable positive-support conditional costs share the same original accepted value distribution.
            lcat=[s+packet_delta*POW_SCALE for s in nested["variants"]["lazy"]["categorical_B_ticks_at_2p112"]]
            ecat=[s+global_delta*POW_SCALE for s in nested["variants"]["eager"]["categorical_B_ticks_at_2p112"]]
            fkcat=[(allkey["globally_packed_BF16_K_B"]+LINE)*POW_SCALE+ROW*s
                   for s in nested["categorical_value_occupancy_ticks_at_2p112"]]
            def lt(a,b):
                assert a[1]<b[0] or b[1]<a[0]
                return a[1]<b[0]
            oms=adaptive["criteria"]["mass_1_over_40"];val=adaptive["criteria"]["RMS_value"]
            mas=adaptive["criteria"]["RMS_mass"]
            co=allkey["criteria"]["mass_1_over_40"];cv=allkey["criteria"]["RMS_value"]
            rows={"layer":l,"rows":n,"lazy_default_B":float(F(lazy_n,den)),
                  "global_eager_default_B":float(F(eager_n,den)),
                  "ordinary_lazy_B":oms["lazy"]["source_index_B"],"ordinary_eager_global_B":oms["eager"]["global_eager_B"],
                  "value_RMS_lazy_B":val["lazy"]["source_index_B"],"value_RMS_eager_global_B":val["eager"]["global_eager_B"],
                  "global_allK_value_RMS_B":cv["globally_packed_K_plus_norm_V_B"],
                  "categorical_lazy_outward_B":[lcat[0]//POW_SCALE,-(-lcat[1]//POW_SCALE)],
                  "categorical_global_eager_outward_B":[ecat[0]//POW_SCALE,-(-ecat[1]//POW_SCALE)],
                  "categorical_global_allK_outward_B":[fkcat[0]//POW_SCALE,-(-fkcat[1]//POW_SCALE)]}
            flag={"default_lazy_vs_eager_global":lazy_n<eager_n,"default_lazy_vs_eager_packet":lazy_n<eager_packet_n,
                  "ordinary_vs_eager_global":oms["lazy"]["source_index_B"]<oms["eager"]["global_eager_B"],
                  "ordinary_vs_raw_allK":oms["lazy"]["source_index_B"]<co["source_index_B"],
                  "ordinary_vs_global_allK":oms["lazy"]["source_index_B"]<co["globally_packed_K_plus_norm_V_B"],
                  "ordinary_keyside_vs_rawkey":oms["lazy"]["key_side_B"]<ROW*n,
                  "ordinary_keyside_vs_globalkey":oms["lazy"]["key_side_B"]<allkey["globally_packed_BF16_K_B"],
                  "RMSmass_vs_eager_global":mas["lazy"]["source_index_B"]<mas["eager"]["global_eager_B"],
                  "RMSvalue_vs_eager_global":val["lazy"]["source_index_B"]<val["eager"]["global_eager_B"],
                  "RMSvalue_vs_raw_allK":val["lazy"]["source_index_B"]<cv["source_index_B"],
                  "RMSvalue_vs_global_allK":val["lazy"]["source_index_B"]<cv["globally_packed_K_plus_norm_V_B"],
                  "categorical_vs_eager_global":lt(lcat,ecat),"categorical_vs_global_allK":lt(lcat,fkcat),
                  "static_RMSvalue_vs_raw_allK":static["variants"]["time-4-cell"]["closure"]["RMS_value"]["source_index_B"]<
                          static["all_K_sorted_exact_scores_control"]["RMS_value"]["source_index_B"]}
            # The registered bit-plane sensitivity also includes every prior code-only stream in its minimum.
            sensitivity=json.loads((HERE/"packing-sensitivity.json").read_text())["layers"]
            small=next(c["best_global_codes_only_B"] for g in sensitivity if g["layer"]==l for c in g["calls"] if c["rows"]==n)
            flag["default_lazy_plus_tape_vs_smallest_fourbit"]=lazy_n+pack["external_tape_B"]*den<small*den
            rows["frozen_lazy_with_external_tape_B"]=float(F(lazy_n,den)+pack["external_tape_B"])
            rows["cheapest_tested_code_only_B"]=small
            for k,v in flag.items():
                counts[k]+=int(v)
            kw=data["key_words"][:n];qw=data["query_words"][j]
            kg,qg=grid(kw),grid(qw)
            dots=integer_dot(decode(kw,kg),decode(qw,qg));m=dots.max(axis=0)
            num=Tickets(kg+qg)
            truth=num.floors(dots,m);wl,wh=weight_bounds(num,dots,m)
            marks,_,_=tape(l,n,p)
            hs=(marks[:,None]<=truth[:p])
            keep=np.ones(n,dtype=bool);keep[:p]=hs.any(axis=1)
            omt=[]
            for h in range(2):
                a,b=sum(wl[~keep,h]),sum(wh[~keep,h])
                c,d=sum(wl[keep,h]),sum(wh[keep,h])
                omt.append([str(F(a,a+d)),str(F(b,b+c))])
            rows["fixed_default_true_ordinary_omission_intervals"]=omt
            rows["fixed_default_retained_pool_IDs"]=np.flatnonzero(keep[:p]).tolist()
            rows["comparisons"]=flag;calls.append(rows)
    return {"calls":calls,"count_over_12":counts}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path);a=p.parse_args()
    dumps(a.output,run())
