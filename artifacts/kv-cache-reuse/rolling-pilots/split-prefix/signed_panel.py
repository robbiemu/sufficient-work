import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

import paid
from lifetime import signed_state

r = paid.OUT
capture = paid.CAPTURES / "smollm3/pg19-65536/layer_17.npz"
assert paid.prior.digest(capture) == paid.prior.TEST_SHA
packet = paid.old.PRIOR_PACKET
path = packet/"signed_adaptive.py"
program = path.read_text().split('\nreceipt = json.loads(',1)[0]
# Load the unchanged signed adaptive routine without executing its pinned CLI loop.
sys.argv = [str(path), str(capture), str(packet)]
scope = {"__name__": "signed_paid"}
exec(compile(program, str(path), "exec"), scope)
path_a = paid.P.parent/"cadence.py"
sys.path.insert(0, str(path_a.parent))
spec = importlib.util.spec_from_file_location("signed_analytic", path_a)
analytic = importlib.util.module_from_spec(spec)
spec.loader.exec_module(analytic)
with np.load(capture, allow_pickle=False) as z:
    pos = z["query_positions"]
    q = paid.prior.decode(z["q"][:,:4])
    k = z["k"][:,0].copy()
    v = z["v"][:,0].copy()
kd = paid.prior.decode(k)
abs_k = np.abs(kd).max(1)
goals = json.loads((r/"cadence.json").read_text())["rows"]
cadence = paid.old.REPO/"artifacts/kv-cache-reuse/rolling-pilots/progressive-prefix/cadence.jsonl"
expected = {d["offset"]: d for d in map(json.loads,cadence.read_text().splitlines())}
atlas = analytic.signed_atlas(k[:expected[383]["pool"]])
results, states = [], {}
for item in goals:
    i = item["offset"]
    row = expected[i]
    m, n = row["pool"], int(pos[i])+1
    assert m + row["tail"] == n and not row["fallback"]
    if m not in states:
        states[m] = signed_state(k[:m])
    cache = states[m]
    plan = paid.prior.SignedPlan.encode(k[:m])
    nraw = plan.raw_pages.sum()
    fixed = (len(cache.metadata) + int(nraw)*paid.PAGE*paid.ROW +
             int(plan.bytes_by_page[~plan.raw_pages].sum()) + (n-m)*paid.ROW)
    tp_seed = paid.old.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
    marks = paid.old.ref.ClockForest(paid.old.ref.dyadic_roots(m),tp_seed).complete(m)
    assert paid.prior.sha(marks.astype("<f8").tobytes()) == row["mark_sha256"]
    dots, lo, hi = analytic.matrix_dot(q[i], kd[:n], abs_k[:n])
    signed, pivot, bands, hashes = analytic.signed_prices(q[i], atlas, lo, hi, dots, marks,
                                    np.asarray(row["stop"]), plan.raw_pages, fixed)
    assert (signed, bands, hashes) == (row["signed_query_B"], row["line_counts"], row["transcript"])
    goal = dict(after_pivot_B=pivot, line_counts_by_next_stage=bands,
                total_K_B=signed, transcript=hashes)
    result = scope["adaptive_read"](cache,q[i],k[:n],v[:n],m,marks,goal)
    assert result["stops"] == row["stop"] and result["signed_K"] == item["signed_K_B"]
    result.update(offset=i, pivot_K_B=pivot)
    print(i,result["signed_K"],pivot,flush=True)
    results.append(result)
(r/"signed_actual_22.json").write_text(json.dumps(results,indent=2,sort_keys=True)+"\n")
