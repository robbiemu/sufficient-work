import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

import paid
from lifetime import signed_state

out = paid.OUT
case = ("qwen3","ruler-32768",13)
capture, manifest, capture_sha = paid.screen.transfer.verify_case(paid.CAPTURES,*case)
qwen = paid.OUT/"qwen3-ruler-32768-L13-G0.json"
qwen = json.loads(qwen.read_text())
assert qwen["archive_sha256"] == capture_sha
packet = paid.old.PRIOR_PACKET
path = packet/"signed_adaptive.py"
sys.argv = [str(path), str(capture), str(packet)]
scope = {"__name__":"signed_control"}
exec(compile(path.read_text().split('\nreceipt = json.loads(',1)[0],str(path),"exec"),scope)
path_a = paid.P.parent/"cadence.py"
sys.path.insert(0, str(path_a.parent))
spec = importlib.util.spec_from_file_location("signed_analytic",path_a)
analytic = importlib.util.module_from_spec(spec)
spec.loader.exec_module(analytic)

with np.load(capture,allow_pickle=False) as z:
    pos = z["query_positions"]
    heads = z["q"].shape[1] // z["k"].shape[1]
    q = paid.prior.decode(z["q"][:,:heads])
    k = z["k"][:,0].copy()
    v = z["v"][:,0].copy()
assert pos.tolist() == manifest["query_positions"]
kd = paid.prior.decode(k)
abs_k = np.abs(kd).max(1)
atlas = analytic.signed_atlas(k[:qwen["rows"][-1]["pool"]])
writer = paid.SplitWriter(paid.old.load_producer(paid.P))
verified = []
for x in (qwen["rows"][0], qwen["rows"][-1]):
    i, m, n = x["offset"], x["pool"], int(pos[x["offset"]])+1
    assert m == (n-64)//paid.PAGE*paid.PAGE
    assert m + x["tail"] == n and not x["fallback"]
    writer.advance(k,v,m)
    cache = signed_state(k[:m])
    plan = paid.prior.SignedPlan.encode(k[:m])
    raw = plan.raw_pages
    fixed = (len(cache.metadata) + int(raw.sum())*paid.PAGE*paid.ROW +
             int(plan.bytes_by_page[~raw].sum()) + (n-m)*paid.ROW)
    identity = (case[0],manifest["workload"],manifest["nominal_context"],case[2],0,n-1)
    seed = paid.old.ref.seed_for(identity,0)
    tape = paid.old.ref.ClockForest(paid.old.ref.dyadic_roots(m),seed).complete(m)
    dh = paid.prior.sha(tape.astype("<f8").tobytes())
    dots, lo, hi = analytic.matrix_dot(q[i],kd[:n],abs_k[:n])
    signed, pivot, bands, hashes = analytic.signed_prices(q[i],atlas,lo,hi,dots,tape,
                                    np.asarray(x["stops"]),raw,fixed)
    assert signed == x["signed_K_B"] and hashes == x["transcript"]
    cmp = dict(after_pivot_B=pivot,line_counts_by_next_stage=bands,total_K_B=signed,transcript=hashes)
    s = scope["adaptive_read"](cache,q[i],k[:n],v[:n],m,tape,cmp)
    assert s["stops"] == x["stops"]
    row = dict(zip(("model","workload","nominal","layer","group","position"),identity))
    row.update(offset=i,m=m,n=n,replicas=[dict(stops={"entry":{"levels":x["stops"]}},shared_mark_sha256=dh)])
    c = paid.run_query(writer,q[i],k,v,row,{"signed_selective":cmp})
    v2 = x["variants"]["base2-checkpoint8"]
    assert c["rank_row_mask_sha256"] == v2["reveal_mask_sha256"]
    assert c["checkpoint_line_ids_sha256"] == v2["row_directory_line_sha256"]
    print(i, c["paid_K_B"], c["signed_K_B"], c["paid_K_B"]-v2["paid_K_B"], c["K_margin_B"], flush=True)
    verified.append(dict(split=c,signed=s,terminal_K_B=v2["paid_K_B"]))
(out/"qwen_actual_2.json").write_text(json.dumps(dict(archive_sha256=capture_sha,rows=verified),indent=2,sort_keys=True)+"\n")
