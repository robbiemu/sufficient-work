"""Diagnose existing interior-seal failures with the actual omitted total granted."""
from argparse import ArgumentParser
import json
from pathlib import Path
import struct
import sys

import numpy as np


def screen(d, q, keys, values, dots, m, n, phase, current, aligned):
    rank = np.fromfile(current / f"physical-{7000}-{phase}" / "rank.bin", dtype="<u2").astype(int)
    ids = np.r_[rank, np.arange(65024, m)]
    paid = d.raw_subset(q, keys[:n], ids, m, n)
    vmax = struct.unpack_from("<d", (current / f"norm-{m}.bin").read_bytes())[0]
    omitted = np.ones(n, dtype=bool)
    omitted[paid["raw_ids"]] = False
    true_pivot = dots.argmax(axis=1)
    difference = dots.max(axis=1) - paid["exact_dots"]
    weight_max = d.iv.exp_bounds(*d.iv.shifted_dot_bounds(dots, dots.max(axis=1), 128))[1]
    ordinary = d.iv.positive_sum_bounds(weight_max[:, omitted])[1]
    true_pivot_certified = np.all(difference == 0)
    result = dict(
        aligned=aligned, true_pivot=true_pivot.tolist(), paid_pivot=paid["winners"].tolist(),
        paid_pivot_is_global=bool(true_pivot_certified),
        exact_total_upper_at_true_pivot=ordinary.tolist(), variants=[],
    )
    if not true_pivot_certified:
        return result

    seed = d.pr.ref.seed_for(("smollm3", "pg19", 65536, 17, 0, n-1), 0)
    for factor in (1., 1.25, 1.5, 2., 3., 4.):
        upper = d.iv.up(factor * ordinary)
        store = d.issuer.ValueStore(values[:n], m)
        state = d.issue(q, store, ids, m, n, paid, upper, seed, vmax)
        if state["issued"]:
            d.audit(q, keys[:n], values[:n], ids, m, n, seed, upper, state, paid, upper)
            result["variants"].append(dict(slack=factor, issued=True, stops=state["stops"],
                V_B=state["values"], checks=state["checks"],
                output_sha256=d.sha(state["words"].astype("<f4").tobytes())))
        else:
            result["variants"].append(dict(slack=factor, issued=False, reason=state["reason"],
                                            partial_stops=state.get("partial_stops")))
            break
    return result


def main():
    p = ArgumentParser(description=__doc__)
    for name in ("packet", "original", "aligned", "output"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    sys.path.insert(0, str(args.packet))
    import serve_root as fourier
    d = fourier.d
    d.setup(fourier.REPO)
    with np.load(fourier.RAW/"pg19-65536/layer_17.npz", allow_pickle=False) as z:
        k, v = z["k"][:,0], z["v"][:,0]
        query, position = d.pr.prior.decode(z["q"][:,:4]), z["query_positions"]
    results = []
    for off in (127, 255):
        q, n = query[off], int(position[off])+1
        m = (n-64)//128*128
        dots = np.concatenate([part for _, part in d.iv.iter_bf16_dots(q, d.pr.prior.decode(k[:n]))], axis=1)
        records = [screen(d,q,k,v,dots,m,n,int(off>191),args.original,False),
                   screen(d,q,k,v,dots,m,n,int(off==255),args.aligned,True)]
        results.append(dict(offset=off, profiles=records))
    args.output.write_text(json.dumps(dict(calibration=fourier.CAL, rows=results),indent=2,sort_keys=True)+"\n")
    for r in results:
        print(r["offset"], [(x["aligned"], x["paid_pivot_is_global"], x["exact_total_upper_at_true_pivot"],
            [(v["slack"], v["issued"], v.get("reason")) for v in x["variants"]]) for x in r["profiles"]])


if __name__ == "__main__":
    main()
