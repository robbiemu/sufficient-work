import json
from pathlib import Path

import numpy as np

import paid

tmp = paid.OUT
raw = paid.CAPTURES / "smollm3/pg19-65536/layer_17.npz"
assert paid.prior.digest(raw) == paid.prior.TEST_SHA
rows = json.loads((tmp/"actual_22.json").read_text())
with np.load(raw,allow_pickle=False) as z:
    k,v = z["k"][:,0].copy(),z["v"][:,0].copy()
    q = paid.prior.decode(z["q"][:,:4])
    pos = z["query_positions"]
decode = paid.prior.decode(k)
writer = paid.old.Writer(paid.old.load_producer(paid.P))
writer.advance(k,v,max(row["pool"] for row in rows))
boxes,starts,ends = paid.terminal.payload_atlas(writer)
boxes.update(paid.screen.shallow(writer))
line_hash = paid.terminal.lines_hash
LINE,BAND,GRID = paid.LINE,paid.BAND,paid.old.GRID
I = np.arange(q.shape[1])
for row in rows:
    off, m, levels = row["offset"],row["pool"],np.asarray(row["stops"])
    n = int(pos[off])+1
    assert n==m+row["tail"]
    seed = paid.old.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
    marks = paid.old.ref.ClockForest(paid.old.ref.dyadic_roots(m),seed).complete(m)
    dlo,dhi = paid.prior.scores(q[off],decode[:n])
    winners = np.asarray(row["funded_pivot_winners"])
    floor = dlo[I,winners]
    assert np.all((dhi >= floor[:,None]).sum(1)==1)
    caps = np.full((len(winners),m),np.inf)
    pivots,samples = {},{}
    for d in (2,3,4):
        caps = np.minimum(caps,paid.terminal.box_upper(q[off],boxes[d],m))
        assert np.all(caps >= dhi[:,:m])
        pivots[d] = (caps >= floor[:,None]).any(0)
        weights = paid.wire.upper_weights(caps,floor)
        samples[d] = (paid.prior.up(weights / marks) >= GRID[levels,None]).any(0)
    reveal = samples[4] | pivots[3]
    assert paid.prior.sha(np.packbits(reveal,bitorder="little").tobytes()) == row["rank_row_mask_sha256"]
    assert line_hash(paid.terminal.rank_lines(starts,ends,reveal)) == row["rank_line_ids_sha256"]
    assert line_hash(np.unique(np.flatnonzero(reveal)//BAND*2//LINE)) == row["checkpoint_line_ids_sha256"]
    assert line_hash(np.unique(np.flatnonzero(samples[3])//BAND)) == row["fine_line_ids_sha256"]
    assert line_hash(np.unique(np.flatnonzero(samples[2] | pivots[2])//BAND)) == row["third_line_ids_sha256"]
    print(off, "all masks and line hashes", flush=True)
