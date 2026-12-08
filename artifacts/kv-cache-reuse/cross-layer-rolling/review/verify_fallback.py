"""Exercise the actual cold writer, certificate rejection, and full-code fallback billing."""
from argparse import ArgumentParser
from decimal import Decimal as D, getcontext
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
from verify_rolling import align, to_word, words_to_float
import numpy as np


def main():
    p=ArgumentParser()
    for item in ("repo","program","work"):
        p.add_argument(item,type=Path)
    args=p.parse_args()
    sys.path.insert(0,str(args.program))
    import rolling_replay as roll
    n=192
    root=args.work/"fallback-fixtures"
    out=root/"receipts"
    out.mkdir(parents=True,exist_ok=True)
    getcontext().prec=75
    results={}
    for mode in ("zero_signal","cancelling_scores"):
        case=root/mode
        case.mkdir(exist_ok=True)
        q=np.zeros((1,12,128))
        k=np.zeros((n,2,128))
        v=np.zeros_like(k)
        if mode=="cancelling_scores":
            q[:,:,0]=2.**60
            q[:,:,1]=1
            k[:,:,0]=2.**60
            k[0,:,1]=128
            v[0,:,0]=1
        tape={kk:to_word(vv) for kk,vv in (("q",q),("k",k),("v",v))}
        file=case/"layer_00.npz"
        np.savez(file,**tape,query_positions=np.array([n-1]))
        manifest=dict(id=mode,workload="synthetic",query_positions=[n-1],
                      layer_file_sha256={file.name:sha256(file.read_bytes()).hexdigest()},
                      operand_sha256_le_u16={"0":{key:sha256(arr.tobytes()).hexdigest() for key,arr in tape.items()}})
        (case/"manifest.json").write_text(json.dumps(manifest))
        if mode=="zero_signal":
            roll.trial(args.repo,args.work,root,manifest,0,out,(0,))
            raw=json.loads(gzip.decompress((out/f"{mode}-L00.json.gz").read_bytes()))
            for r in raw["rows"]:
                arm=r["rolling"]
                assert arm["retry"] and arm["reason"]=="unusable normalizer" and arm["bound"]==[0]*6
                bills=arm["bill"]
                assert bills["fallback_read"]==bills["key_read"]+bills["value_read"]
                assert bills["certificate_read"]==896
                assert bills["seal_static_write"]==896
            results[mode]=raw["rows"][0]["rolling"]
        else:
            try:
                roll.trial(args.repo,args.work,root,manifest,0,out,(0,))
            except AssertionError:
                # The standalone retry test independently checks the true output in Decimal.
                logits=q[0,0]@k[:,0].T/np.sqrt(128)
                assert np.unique(logits).size==1
                w=(D(128).sqrt()).exp()
                true=w/(w+n-1)
                binary64_validator=D(1)/n
                gap=(true-binary64_validator)/true.sqrt()
                assert gap>D(".9")
                results[mode]=dict(expected_validator_rejection=True,decimal_target=float(true),
                                   naive_binary64_target=float(binary64_validator),
                                   disparity_in_true_rms=float(gap))
            else:
                raise AssertionError("expected dense floating observer to lose the score difference")
    (args.work/"fallback-ledger.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps({k:v.get("bytes",v) for k,v in results.items()}))


if __name__=="__main__":
    main()
