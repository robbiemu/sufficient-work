"""Check that the integer-pivot winner realizes the dense replay's nominal shift bit for bit."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from replay_index import CURVE,GRID,decode,digest_file,write


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("raw","rows","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    out=[]
    for receipt in sorted(a.rows.glob("*/*/layer_*.json.gz")):
        with gzip.open(receipt,"rt") as f:
            rows=json.load(f)["rows"]
        r=rows[0]
        fn=a.raw/r["model"]/f'{r["workload"]}-{r["nominal"]}'/f'layer_{r["layer"]:02d}.npz'
        assert digest_file(fn)==r["input_sha256"]
        with np.load(fn,allow_pickle=False) as f:
            q=decode(f["q"][:,r["group"]*r["head_count"]:(r["group"]+1)*r["head_count"]])
            k=decode(f["k"][:,r["group"]])
        for row in rows:
            n,m=row["n"],row["m"]
            s=q[row["offset"]] @ k[:n].T/np.sqrt(k.shape[-1])
            winners=row["tree"]["box_paid_pivot"]["pivot_winner_ids"]
            funded=s[np.arange(len(q[0])),winners]
            delta=float(np.max(np.abs(funded-s.max(1))))
            # A BF16 integer tie may induce several equal exact rows. The
            # witness confirms this replay's selected representative has the
            # same binary64 score as the dense replay's selected representative.
            assert np.array_equal(funded,s.max(1)),(row["model"],fn,row["offset"],delta)
            w=np.exp(s[:,:m]-funded[:,None])
            for j in CURVE:
                expected=np.minimum(1.,w/GRID[j]).max(0).sum()
                assert abs(expected-row["fixed_level_expectation"][str(j)])<=1.e-8
            out.append(dict(input_sha256=row["input_sha256"],model=row["model"],workload=row["workload"],
                       nominal=row["nominal"],layer=row["layer"],offset=row["offset"],heads=len(winners),
                       funded_pivot_bit_equal=True,full_curve_checked=True))
    write(a.output,dict(source_sha256=digest_file(Path(__file__)),rows=out))


if __name__=="__main__":
    main()
