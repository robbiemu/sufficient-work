import json
from pathlib import Path

import numpy as np

import paid

r = paid.OUT
signed_records = (paid.old.REPO / "artifacts/kv-cache-reuse/rolling-pilots/progressive-prefix/cadence.jsonl")
signed = {d["offset"]: d for d in map(json.loads, signed_records.read_text().splitlines())}
prior = {d["offset"]: d for d in map(json.loads,
    (paid.screen.SOURCES / "progressive-cadence.jsonl").read_text().splitlines())}
goals = json.loads((r/"cadence.json").read_text())["rows"]
cap = paid.CAPTURES / "smollm3/pg19-65536/layer_17.npz"
assert paid.prior.digest(cap) == paid.prior.TEST_SHA
with np.load(cap, allow_pickle=False) as z:
    pos = z["query_positions"]
    q = paid.prior.decode(z["q"][:,:4])
    k = z["k"][:,0].copy()
    v = z["v"][:,0].copy()
assert len(signed) == len(prior) == len(pos)
writer = paid.SplitWriter(paid.old.load_producer(paid.P))
records = []
for goal in goals:
    i = goal["offset"]
    s = signed[i]
    old = prior[i]
    m,n = s["pool"],s["pool"]+s["tail"]
    assert int(pos[i])+1 == n and m == (n-64)//paid.PAGE*paid.PAGE
    if writer.pool < m:
        writer.advance(k,v,m)
    assert writer.pool == m
    assert not s["fallback"]
    assert old["transcript"] == s["transcript"]
    assert goal["signed_K_B"] == s["signed_query_B"]
    assert goal["progressive_K_B"] == old["paid_K_B"]
    row = dict(model="smollm3",workload="pg19",nominal=65536,layer=17,group=0,position=n-1,
               offset=i,m=m,n=n,replicas=[dict(stops=dict(entry=dict(levels=s["stop"])),
               shared_mark_sha256=s["mark_sha256"])])
    cmp = dict(signed_selective=dict(transcript=s["transcript"],total_K_B=s["signed_query_B"]))
    got = paid.run_query(writer,q[i],k,v,row,cmp)
    for field in ("funded_pivot_rows","common_V_B","rank_pool_rows","sample_proposals",
                  "sampled_rows","fine_line_ids_sha256","rank_line_ids_sha256","rank_row_mask_sha256"):
        assert got[field] == old[field], (i,field,got[field],old[field])
    got["terminal_analytic_K_B"] = goal["paid_K_B"]
    got["terminal_difference_B"] = got["paid_K_B"] - goal["paid_K_B"]
    records.append(got)
    print(i, got["paid_K_B"], got["terminal_difference_B"], got["work"]["envelope_checks"], flush=True)
(r/"actual_22.json").write_text(json.dumps(records,indent=2,sort_keys=True)+"\n")
assert len(records) == 22
print("nonmatches", [(d["offset"],d["terminal_difference_B"]) for d in records if d["terminal_difference_B"]])
