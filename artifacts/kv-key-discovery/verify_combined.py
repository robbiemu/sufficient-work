"""Compute the DEFLATE ledger from total stored key bytes and unopened row counts."""
from collections import defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path

root=Path("/private/tmp/k3-key-discovery.jmMsgM")
def source(name):
    with gzip.open(root/name,"rt") as f:
        return json.load(f)
def query(r):
    return r["prompt"],r["layer"],r["group"],r["position"]
def seal(r):
    return r["prompt"],r["layer"],r["group"],r["pool"]
formats=source("mass/formats.json.gz")
layouts={seal(l):l["layouts"]["deflate"] for l in formats["layouts"]}
mass={query(r):r for r in source("mass/paired.json.gz")["rows"]}
outcomes={query(r):r for r in source("refined-rms.json.gz")["rows"]}
gold=json.loads((root/"combined-summary.json").read_text())["p95"]
columns=defaultdict(lambda: defaultdict(list))
assert len(layouts)==40 and len(outcomes)==len(mass)==256 and set(mass)==set(outcomes)
for ident,r in outcomes.items():
    seal_cost=layouts[seal(r)]
    assert seal_cost["raw_pages"]==0
    n,m=r["n"],r["pool"]
    exact=seal_cost["packed"]+256*(n-m)
    ordinary=mass[ident]["arms"]["40"]["joint"]
    ordinary_keys=exact-128*(ordinary["omitted_rows"]//2)
    omit=n-r["retained_value_rows"]
    assert ordinary["omitted_rows"]%2==omit%2==0
    rms_keys=exact-128*(omit//2)
    values=256*(r["retained_value_rows"]+r["extra_sampled_value_rows"])
    joint=128+rms_keys+values
    dense_k=256*n
    c=columns[r["workload"]]
    c["ordinary_keys_as_fraction_dense"].append(Fraction(ordinary_keys,dense_k))
    c["ordinary_keys_as_fraction_same_full_pack"].append(Fraction(ordinary_keys,exact))
    c["rms_keys_as_fraction_dense"].append(Fraction(rms_keys,dense_k))
    c["rms_keys_as_fraction_same_full_pack"].append(Fraction(rms_keys,exact))
    c["rms_kv_as_fraction_dense"].append(Fraction(joint,2*dense_k))
    c["rms_kv_as_fraction_same_full_pack_plus_dense_values"].append(Fraction(joint,exact+dense_k))
    c["rms_kv_as_fraction_dense_with_staged_draws"].append(Fraction(joint+8*m,2*dense_k))
    c["rms_retained_rows_fraction"].append(Fraction(r["retained_value_rows"],n))
    c["rms_both_outputs_value_rows_fraction"].append(Fraction(values,dense_k))
result={}
for work,fields in columns.items():
    assert all(len(items)==128 for items in fields.values())
    result[work]={key:float(sorted(items)[121]) for key,items in fields.items()}
assert result==gold
print(json.dumps(result,indent=2))
