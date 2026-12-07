"""Check the paid pivot and censored first event stream on 16 pinned calls."""
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from kv_cert_intervals import box_scores, down, exp_bounds, scores, up
from replay_join import CHUNK, D, RowCodes, li, read_operands
from replay_progressive_li import Prefix, packed


def identity(r):
    return tuple(r[k] for k in ("prompt", "layer", "group", "position"))


def recover(q, keys, n, order, pool_u, head_stage, lower, upper, paired):
    end = len(order)
    m = len(pool_u)
    reference_lo, reference_hi = scores(q, keys[:n])
    pivot_need = (upper >= reference_lo.max(1)[:, None]).any(0)
    pivot_ids = np.r_[order[pivot_need], np.arange(end, n)]
    pivot_lo, pivot_hi = scores(q, keys[pivot_ids])
    p_lo, p_hi = pivot_lo.max(1), pivot_hi.max(1)
    assert np.array_equal(p_lo, reference_lo.max(1))
    assert np.array_equal(p_hi, reference_hi.max(1))
    assert np.all(upper[:, ~pivot_need] < p_lo[:, None])

    wl, wu = exp_bounds(down(lower - p_hi[:, None]), up(upper - p_lo[:, None]))
    wu = np.minimum(1., wu)
    tau = li.GRID
    cutoff = tau[head_stage]
    u = pool_u[order]
    possible = np.searchsorted(-tau, -up(wu/u), side="left")
    clipped = np.minimum(possible, len(tau)-1)
    possible_by_stop = possible <= head_stage[:, None]
    ambiguity = possible_by_stop & (wl < up(tau[clipped]*u))
    possible_heavy = wu >= cutoff[:, None]
    asked = (ambiguity | possible_heavy).any(0) | pivot_need
    paid = asked if not paired else np.repeat(asked.reshape(-1,2).any(1), 2)

    # Form nominal exact weights only from the fetched rows and the known pivot.
    pivot = (q @ keys[pivot_ids].T / np.sqrt(D)).max(1)
    seen = np.r_[order[paid], np.arange(end,m)]
    weights = np.exp(q @ keys[seen].T / np.sqrt(D) - pivot[:,None])
    paid_u = pool_u[seen]
    exact_entry = np.searchsorted(-tau, -weights/paid_u, side="left")
    event = np.full((len(q),m), len(tau), dtype=int)
    heavy = np.zeros((len(q),m), dtype=bool)
    event[:,seen] = exact_entry
    heavy[:,seen] = weights >= cutoff[:,None]
    event[:,order[~paid]] = possible[:,~paid]
    event_censored = np.where(event <= head_stage[:,None],event,len(tau))

    # Check against dense truth after all decisions have been reconstructed.
    target = q @ keys[:n].T / np.sqrt(D)
    truth = np.exp(target[:, :m] - target.max(1)[:,None])
    truth_entry = np.searchsorted(-tau, -truth/pool_u, side="left")
    truth_censored = np.where(truth_entry <= head_stage[:,None],truth_entry,len(tau))
    assert np.array_equal(event_censored,truth_censored)
    assert np.array_equal(heavy,truth >= cutoff[:,None])
    assert np.array_equal((event_censored < len(tau)),truth >= cutoff[:,None]*pool_u)
    return int(paid.sum()),int(pivot_need.sum()),int((event_censored < len(tau)).any(0).sum())


def main():
    root,manifest,evidence = map(Path, sys.argv[1:])
    active = json.loads(manifest.read_bytes())
    stops = json.loads((evidence/'caps/stops_first_entry.json').read_bytes())
    s = {identity(r):r for r in stops['rows']}
    with gzip.open(evidence/'first-hit-join.json.gz','rt') as f:
        lloyd = {identity(r):r for r in json.load(f)['rows']}
    with gzip.open(evidence/'caps/progressive_first_entry.json.gz','rt') as f:
        prog = {identity(r):r for r in json.load(f)['rows']}
    packed.test()
    tested = 0
    for pi in (0,4):
        p = active['prompts'][pi]
        for layerfile,digest in p['layer_file_sha256'].items():
            layer = int(Path(layerfile).stem.rsplit('_',1)[-1])
            q, k, _ = read_operands(root,p,layerfile,digest)
            for group in range(2):
                keys = li.decode(k[:,group])
                for offset in (0,63):
                    pos = p['query_positions'][offset]
                    row = (p['id'],layer,group,pos)
                    n,m = s[row]['n'],s[row]['pool']
                    u = 1 - np.random.default_rng(np.random.SeedSequence([7,pi,layer,group,pos])).random(m)
                    queries = li.decode(q[offset,group*6:group*6+6])
                    seal = m//CHUNK*CHUNK
                    cap = RowCodes.encode(keys[:seal], 'lloyd',4)
                    lower, upper = cap.score_intervals(queries)
                    first = lloyd[row]['arms']['first_hit_plus_paid']
                    paid,pivot,sample = recover(queries,keys,n,np.arange(seal),u,np.array(first['levels']),lower,upper,False)
                    assert paid + n - seal == first['ledger']['raw_key_rows']
                    assert pivot == first['ledger']['pivot_pool_rows']
                    assert sample == first['pool_samples']
                    cap = Prefix.encode(k[:m,group])
                    assert not cap.already_exact.any()
                    lower, upper = box_scores(queries,cap.lo,cap.hi)
                    direct = s[row]['methods']['first_entry']
                    paid,pivot,sample = recover(queries,keys,n,np.arange(m),u,np.array(direct['levels']),lower[0],upper[1],True)
                    assert paid * 64 == prog[row]['methods']['first_entry_light_only']['suffix_line_bytes']
                    assert sample == direct['sampled_rows']
                    tested += 1
    print(f"{tested} group calls independently matched the paid pivot, censored per-head first entries, heavy and sampled masks, and exact-key or suffix-line counts in both first-entry readers.")


if __name__ == "__main__":
    main()
