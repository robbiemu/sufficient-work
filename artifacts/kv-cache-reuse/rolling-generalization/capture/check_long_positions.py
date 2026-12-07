"""Compare native production operands with official first-layer attention at long positions."""
from argparse import ArgumentParser
from hashlib import sha256
import importlib
import json
from pathlib import Path

import numpy as np
import torch
import transformers
from transformers import AutoModelForCausalLM


class Captured(Exception):
    """Stop the reference after obtaining its official first-layer Q, K and V."""


def match(measured_bits, reference):
    measured=(measured_bits.astype("<u4")<<16).view("<f4").astype("f8").ravel()
    other=reference.float().numpy().astype("f8").ravel()
    assert measured.shape==other.shape
    nm,no=np.linalg.norm(measured),np.linalg.norm(other)
    return dict(relative_l2=float(np.linalg.norm(measured-other)/no),
                cosine=float(np.dot(measured,other)/(nm*no)),
                bf16_equal_fraction=float(np.mean(measured==other)))


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("--workload",choices=("pg19","ruler"),default="pg19")
    args=ap.parse_args()
    torch.set_num_threads(2)
    results=[]
    with torch.inference_mode():
        for key in ("qwen2","qwen3","smollm3"):
            folder=args.root/"models"/key
            model=AutoModelForCausalLM.from_pretrained(folder,dtype=torch.bfloat16,
                                                       attn_implementation="eager",local_files_only=True).eval()
            mod=importlib.import_module("transformers.models."+key+".modeling_"+key)
            real=mod.eager_attention_forward
            for n in (16384,32768,65536):
                path=args.root/"raw"/key/f"{args.workload}-{n}"
                manifest=json.loads((path/"manifest.json").read_text())
                tokens=np.load(path/"token_ids.npy",allow_pickle=False)
                n0=manifest["prefill_length"]
                # Early prefill, last prefill row, first decode and both sides of every seal.
                decode=np.asarray([0,126,127,254,255,382,383],dtype=int)
                positions=np.asarray([0,1,127,n0-1,*(n0+decode).tolist()],dtype=int)
                observed={}
                def tap(attn,q,k,v,*args,**kwargs):
                    assert attn.layer_idx==0
                    observed.update({name:t[0].transpose(0,1).contiguous()
                                     for name,t in zip(("q","k","v"),(q,k,v))})
                    raise Captured
                mod.eager_attention_forward=tap
                try:
                    model(torch.tensor([tokens[positions].astype("i8").tolist()]),
                          position_ids=torch.tensor([positions.tolist()]),use_cache=False)
                    raise AssertionError("Official eager first-layer hook was not reached")
                except Captured:
                    pass
                finally:
                    mod.eager_attention_forward=real
                with np.load(path/"layer_00.npz",allow_pickle=False) as raw:
                    metrics={name:match(raw[name][positions],observed[name]) for name in ("k","v")}
                    metrics["q"]=match(raw["q"][decode],observed["q"][-len(decode):])
                r=dict(case=manifest["id"],absolute_positions=positions.tolist(),query_offsets=decode.tolist(),
                       manifest_sha256=sha256((path/"manifest.json").read_bytes()).hexdigest(),
                       config_extrapolation=manifest["extrapolates_configured_max"],metrics=metrics)
                results.append(r)
                print(r["case"],{k:round(v["cosine"],9) for k,v in metrics.items()},flush=True)
            del model
    packet=dict(reference="Official Transformers first-layer eager-attention operands, PyTorch CPU BF16, actual production token IDs and absolute positions. Rows can be calculated independently before the first attention contraction.",
                transformers=transformers.__version__,torch=torch.__version__,cases=results,
                minimum_cosine=min(v["cosine"] for r in results for v in r["metrics"].values()),
                maximum_relative_l2=max(v["relative_l2"] for r in results for v in r["metrics"].values()))
    (args.root/f"long-position-check-{args.workload}.json").write_text(json.dumps(packet,sort_keys=True,indent=2)+"\n")


if __name__=="__main__":
    main()

