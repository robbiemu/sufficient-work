import json
from pathlib import Path

import numpy as np

import paid
from lifetime import signed_state

LINE, PAGE, ROW = paid.LINE, paid.PAGE, paid.ROW
r = paid.OUT
wanted = json.loads((r/"cadence.json").read_text())
archive = paid.CAPTURES / "smollm3/pg19-65536/layer_17.npz"
assert paid.prior.digest(archive) == paid.prior.TEST_SHA
with np.load(archive,allow_pickle=False) as z:
    k = z["k"][:,0]
    v = z["v"][:,0]

def dir_cost(before, after, *, append):
    bw = len(before)
    aw = len(after)
    npages = (aw + LINE - 1) // LINE
    changed = [i for i in range(npages) if
               (i * LINE + LINE > bw if append else
                before[i*LINE:(i+1)*LINE].ljust(LINE,b"\0") != after[i*LINE:(i+1)*LINE])]
    if not bw:
        # An empty directory allocates and publishes every new line, including all-zero lines.
        assert append or len(changed) == npages
    return len(changed)*LINE, sum(i*LINE < bw for i in changed)*LINE

writer = paid.SplitWriter(paid.old.load_producer(paid.P))
signed_previous = None
last_pool = 0
sprev = b""
pdirs = [b"",b""]
p_data_total = 0
for row in wanted["writer"]:
    m = row["pool"]
    w = writer.advance(k,v,m)
    cache = signed_state(k[:m])
    sn = cache.metadata
    signed_size = len(cache.stream)
    if signed_previous is not None:
        assert cache.stream.startswith(signed_previous.stream)
    signed_dir_write, signed_dir_read = dir_cost(sprev,sn,append=False)
    assert len(sn) % LINE == 0
    assert signed_dir_read == row["signed_unbuffered_directory_read_B"]
    assert signed_size+len(sn) == row["signed_sealed_K_B"]
    saved_size = 0 if signed_previous is None else len(signed_previous.stream)
    assert signed_size-saved_size+signed_dir_write == row["signed_fused_write_B"]
    pnow = [np.asarray(writer.offsets, dtype="<u8").tobytes(), bytes(writer.locators)]
    cd = [dir_cost(before, after, append=True) for before,after in zip(pdirs,pnow)]
    page_bytes = len(writer.base)+len(writer.plane3)+len(writer.fine)+len(writer.rank)
    assert sum(d[1] for d in cd) == row["candidate_unbuffered_directory_read_B"]
    assert page_bytes-p_data_total+sum(d[0] for d in cd) == row["candidate_fused_write_B"]
    assert page_bytes+sum((len(b)+LINE-1)//LINE*LINE for b in pnow) == row["candidate_sealed_K_B"]
    assert (m-last_pool)*ROW == row["candidate_only_standalone_key_reread_B"]
    assert row["candidate_sealed_K_B"] == w["index_and_backing_B"]
    print(m, cd, (signed_dir_write, signed_dir_read), flush=True)
    last_pool, pdirs, p_data_total, sprev, signed_previous = m, pnow, page_bytes, sn, cache
print("All four write/capacity/RMW/Reread ledgers verified")
