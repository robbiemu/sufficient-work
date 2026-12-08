"""Direct ordinary-mass upper on already purchased row-prefix addresses."""
import json
from pathlib import Path
import sys

import numpy as np

import row_reader as row3

wire = row3.wire
ref = row3.ref
prior = row3.prior
PAGE = row3.PAGE


def main(capture, result):
    assert prior.digest(capture) == prior.TEST_SHA
    path = Path("artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz")
    source = prior.read_json_gz(path)["rows"]
    with np.load(capture, allow_pickle=False) as z:
        q = prior.decode(z["q"][[0,-1], :4])
        keys = z["k"][:,0]
        vals = z["v"][:,0]
    writer = row3.Writer()
    for row,query,receipt in zip(source,q,json.loads(result.read_bytes())["results"]):
        m,n = row["m"],row["n"]
        writer.advance(keys, vals, m)
        bounds = row3.PaidRows(writer,query)
        scores = wire.RawKeys(query,keys[:n],m)
        shift, lower, wins = row3.paid_pivot(scores,bounds,m)
        seed = ref.seed_for(tuple(row[a] for a in ("model","workload","nominal","layer","group","position")),0)
        levels, _, _, _, _, seen, _, _ = wire.sample_adaptively(
            scores,bounds,vals[:n],m,shift,lower,seed,writer.vmax)
        assert list(levels) == receipt["stops"]
        assert prior.sha(np.packbits(scores.paid[:m],bitorder="little").tobytes()) == receipt["raw_row_address_mask_sha256"]
        win = scores.hi[np.arange(len(query)),wins]
        weight_lo = prior.exp_bounds(prior.down(scores.lo[:,scores.paid] - win[:,None]),
                                       prior.up(scores.hi[:,scores.paid] - lower[:,None]))[0]
        opened = prior.pos_sum(weight_lo)[0]
        weight_hi = wire.upper_weights(bounds.hi[:,~scores.paid[:m]], lower)
        unopened = prior.pos_sum(weight_hi)[1]
        upper = prior.up(unopened / prior.down(unopened + opened))
        actual = np.array(receipt["unopened_ordinary_mass"])
        assert np.all(actual <= upper)
        print(json.dumps(dict(offset=row["offset"], ordinary_mass_actual=actual.tolist(),
                              ordinary_mass_fraction_upper=upper.tolist(),
                              level=levels.tolist(), rows=int(scores.paid[:m].sum()))))


if __name__ == "__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))

