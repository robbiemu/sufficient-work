"""Optional physical linear-reader and row-cap break-even controls on every middle endpoint."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from paid_signed_control import replay
from replay_index import ClockForest, GRID, MODELS, ROW, SHA, decode, digest_file, dyadic_roots, seed_for, write


def row_margin(raw,receipt,paid,out):
    with gzip.open(paid,"rt") as f:
        wire=json.load(f)
    with gzip.open(receipt,"rt") as f:
        row=json.load(f)["rows"][-1]
    n,m=row["n"],row["m"]
    with np.load(raw,allow_pickle=False) as f:
        words=f["k"][:n,row["group"]]
        qwords=f["q"][-1,:row["head_count"]]
    q=decode(qwords)
    s=q @ decode(words).T / np.sqrt(q.shape[1])
    w=np.exp(s-s.max(1)[:,None])
    js=row["replicas"][0]["stops"]["entry"]["levels"]
    p=np.minimum(1.,w[:,:m]/GRID[js,None]).max(0)
    ident=(row["model"],row["workload"],row["nominal"],row["layer"],row["group"],row["position"])
    u=ClockForest(dyadic_roots(m),seed_for(ident,0)).complete(m)
    primary=row["replicas"][0]
    assert SHA(u.astype("<f8").tobytes())==primary["shared_mark_sha256"]
    # With a uniform additive logit inflation d, a row is proposed if
    # d >= log(U_i)-log(max_h min(1,w_hi/tau_h)).
    crossings=np.sort(np.log(u)-np.log(p))
    sample=int((crossings<=0).sum())
    assert sample==primary["stops"]["entry"]["rows"]
    result={}
    for name,baseline in (("full",wire["actual_full_packed_B"]),("paid",wire["paid_signed_K_B"])):
        for ht,headers in (("free",0),("actual_chronological_headers",row["tree"]["box_paid_pivot"]["header_B"])):
            cost0=(sample+n-m)*ROW+headers
            max_rows = (int(baseline)-1-headers)//ROW-(n-m)
            # Strictly below the comparator. At the critical value the
            # next row enters and strictly lower traffic is no longer guaranteed.
            delta = (float(crossings[max_rows]) if 0<=max_rows<m else None)
            result[f"{name}/{ht}"]=dict(baseline_B=baseline,headers_B=headers,
                    zero_inflation_B=cost0,headroom_B=baseline-cost0,
                    max_pool_rows_for_strict_win=max_rows,
                    first_unaffordable_additive_logit=delta,
                    extra_candidate_rows_available=max_rows-sample)
    write(out,dict(source_sha256=digest_file(Path(__file__)),input_sha256=row["input_sha256"],
            receipt_sha256=digest_file(receipt),paid_sha256=digest_file(paid),identity=ident,
            pool=m,sampled=sample,cases=result))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("raw","rows","out"):
        p.add_argument(k,type=Path)
    args=p.parse_args()
    for model,(L,_,_) in MODELS.items():
        layer=(L-1)//2
        for c in sorted((args.rows/model).glob("*/")):
            receipt=c/f"layer_{layer:02d}.json.gz"
            meta=args.raw/model/c.name/"manifest.json"
            if not receipt.exists() or not meta.exists():
                continue
            raw=meta.with_name(f"layer_{layer:02d}.npz")
            target=args.out/"paid_signed"/f"{model}-{c.name}.json.gz"
            if target.exists():
                with gzip.open(target,"rt") as f:
                    prev=json.load(f)
                current = ((prev["source_sha256"]==digest_file(Path(__file__).with_name("paid_signed_control.py")))
                    and prev["source_receipt_sha256"]==digest_file(receipt))
            else:
                current=False
            if not current:
                replay(raw,receipt,target)
            margin=args.out/"margin"/target.name
            if margin.exists():
                with gzip.open(margin,"rt") as f:
                    prev=json.load(f)
                if prev["paid_sha256"]==digest_file(target) and prev["source_sha256"]==digest_file(Path(__file__)):
                    continue
            row_margin(raw,receipt,target,margin)


if __name__=="__main__":
    main()
