"""Authenticated exact shifted-score diagnostic; the reader would not see these scores."""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np


def decode(array):
    return (array.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def main():
    parser = argparse.ArgumentParser()
    for arg in ("repo", "archive", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.repo / "scripts"))
    import kv_cert_intervals as iv

    assert hashlib.sha256(args.archive.read_bytes()).hexdigest() == "539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495"
    with np.load(args.archive, allow_pickle=False) as raw:
        keys = decode(raw["k"][:,0])
        queries = decode(raw["q"][:,:4])
        values = decode(raw["v"][:,0])
        positions = raw["query_positions"]
    table = []
    for offset in (0, 383):
        q = queries[offset]
        n = int(positions[offset])+1
        m = (n-64)//128*128
        dots = np.concatenate([b for start, b in iv.iter_bf16_dots(q, keys[:n])], axis=1)
        maxima = dots.max(axis=1)
        shifted_lo, shifted_hi = iv.shifted_dot_bounds(dots, maxima, 128)
        shifted = (shifted_hi+shifted_lo)*.5
        unshifted = np.ldexp(dots.astype(float), -266) / math.sqrt(128)
        exact_pivot = dots.argmax(axis=1)
        assert np.max(np.abs(q @ keys[:n].T/math.sqrt(128)-unshifted)) < 1e-10
        wlo, whi = iv.exp_bounds(shifted_lo, shifted_hi)
        mass_hi = iv.positive_sum_bounds(whi)[1]
        norms = iv.norm_bounds(values[:n])
        vmax = max(norms[1][:m])
        vret = max(norms[1])
        stops = (39,39,31,38) if not offset else (32,36,32,43)
        caps = np.log(.05*mass_hi*vret/vmax/(m-np.floor((3609984 if not offset else 3418240)/256)+(n-m)))
        necessary_rows = np.any(shifted_lo[:,:m] > caps[:,None],axis=0)
        base = (3609984 if not offset else 3418240)
        allowance = [.02727676877112975,.005569160534959847,.008683344626964665,.013469365487165572] if not offset else [.012834419438021443,.007729325987229389,.010920170281336971,.0041573237082039504]
        paperlate = np.log(np.array(allowance)/(m-base//256+n-m))
        row = dict(offset=offset, n=n, m=m, head_pivots=exact_pivot.tolist(), scores=unshifted.max(1).tolist(),
                   norm_q=np.linalg.norm(q,axis=1).tolist(), truncated_norms=np.quantile(np.linalg.norm(keys[:m],axis=1),[0,.25,.5,.75,.99,1]).tolist(),
                   mass_hi=mass_hi.tolist(), vmax=float(vmax), vret_over_vmax=float(vret/vmax),
                   single_cap_optimistic_score_threshold=caps.tolist(), single_cap_mandatory_union=int(necessary_rows.sum()), 
                   single_cap_mandatory_K_B=(int(necessary_rows.sum())+n-m)*256,
                   original_stops=list(stops), cutoff=[])
        for label, gap in ([("pivot", np.zeros(4)), ("original_tau", np.array(stops)*math.log(2)/4), ("late_replayed_allowance", -paperlate),
                            ("necessary_budget_per_head", -caps)] + [(f"gap-{j}", np.ones(4)*j) for j in range(1,20)]):
            if label == "pivot":
                hit = dots[:,:m] == maxima[:,None]
            else:
                hit = shifted_lo[:,:m] >= -gap[:,None]
                assert np.array_equal(hit,shifted_hi[:,:m] >= -gap[:,None])
            union = np.any(hit,axis=0)
            row["cutoff"].append(dict(label=label, gap=gap.tolist(), head_count=hit.sum(1).tolist(), union=int(union.sum()),
                                      min_row_B=(int(union.sum())+n-m)*256,
                                      max_rule_mass=(np.exp(-gap)*(m-union.sum())).tolist(),
                                      actual_omitted_mass=((wlo[:, :m][:,~union]+whi[:, :m][:,~union])*.5).sum(1).tolist()))
        np.savez(args.output.with_name(f"g{offset}.npz"), q=q, keys=keys[:m], centered=keys[:m].mean(0),
                 unshifted=unshifted[:,:m], shifted=shifted[:,:m], maxima=unshifted.max(1),
                 necessary_cut=caps, late_cut=paperlate, stops=np.asarray(stops), tail=np.array(n-m))
        table.append(row)
        print(offset, "necessary", caps.tolist(), int(necessary_rows.sum()), row["single_cap_mandatory_K_B"], "pivots", exact_pivot,flush=True)
    with args.output.open("x") as out:
        json.dump(table,out,indent=2,sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
