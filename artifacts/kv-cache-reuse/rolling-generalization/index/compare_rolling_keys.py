"""Pair the cap index to the growing value-reader's separately encoded exact K scan."""
import argparse
import gzip
import json
from pathlib import Path

from replay_index import MODELS, PAGE, ROW, digest_file, write
from summarize_index import stats


def load(path):
    with gzip.open(path,"rt") as f:
        return json.load(f)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("rows","rolling","output"):
        p.add_argument(k,type=Path)
    p.add_argument("--require-complete",action="store_true")
    args=p.parse_args()
    answer=[]
    for f in sorted(args.rows.glob("*/*/layer_*.json.gz")):
        case=load(f)["rows"]
        r=case[0]; tag=f'{r["model"]}-{r["workload"]}-{r["nominal"]}'
        target=args.rolling/f'{tag}-L{r["layer"]:02d}.json.gz'
        if not target.exists():
            continue
        rolling=load(target)
        assert r["input_sha256"]==rolling["capture_sha256"] and rolling["case"]==tag
        select={(c["group"],c["offset"]):c for c in rolling["rows"]}
        assert len(select)==len(rolling["rows"])
        wire={w["group"]:w for w in rolling["wire"]}
        for row in case:
            c=select[row["group"],row["offset"]]
            assert c["position"]==row["position"] and row["m"]==PAGE*c["pages"]
            base=c["arms"]["complete"]["bill"]["key_read"]
            tail=(row["n"]-row["m"])*ROW
            dir_B=base-sum(wire[row["group"]]["keys"][:c["pages"]])-tail
            assert dir_B>=0 and dir_B%128==0
            fam=row["compressed_exact_K"]["signed_lines_B"]
            real=row["tree"]["box_paid_pivot"]["signed_lines_with_headers_B"]
            answer.append(dict(model=row["model"],workload=row["workload"],nominal=row["nominal"],
                layer=row["layer"],position=row["position"],offset=row["offset"],group=row["group"],
                rolling_receipt_sha256=digest_file(target),index_receipt_sha256=digest_file(f),
                input_sha256=row["input_sha256"],rolling_full_exact_K_B=base,rolling_key_directory_B=dir_B,
                signed_full_over_rolling_full=fam/base,
                box_plus_signed_over_rolling_full=real/base,observed_sample_raw_over_rolling_full=
                    row["ideal_row_reveals"]["raw_rows_B"]/base))
    if args.require_complete:
        assert {(r["model"],r["workload"],r["nominal"],r["layer"],r["offset"]) for r in answer}=={
          (mod,w,n,l,o) for mod,(L,_,_) in MODELS.items() for w in ("pg19","ruler")
          for n in (16384,32768,65536) for l in (0,(L-1)//2,L-1) for o in (0,383)}
    if not answer:
        raise ValueError("no matched rolling receipts")
    ds=stats(r["box_plus_signed_over_rolling_full"] for r in answer)
    ds2=stats(r["signed_full_over_rolling_full"] for r in answer)
    w=sum(r["box_plus_signed_over_rolling_full"]<1 for r in answer)
    summary=dict(calls=len(answer),box_wins=w,box_plus_signed_K_over_rolling_full=ds,
                 signed_full_K_over_rolling_full=ds2)
    write(args.output,dict(source_sha256=digest_file(Path(__file__)),summary=summary,rows=answer))
    print(summary)


if __name__=="__main__":
    main()
