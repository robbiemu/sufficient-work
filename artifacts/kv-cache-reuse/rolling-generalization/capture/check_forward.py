"""Cross-check a deterministic short forward against Hugging Face's official architecture."""
import argparse
import gc
import importlib
import json
from pathlib import Path
import sys

import numpy as np
from tokenizers import Tokenizer


TEXT = "In this short geography exercise, write the next word in the sentence. The capital of France is"
MODELS = ("qwen2","qwen3","smollm3")


def hf(folder,ids):
    import torch
    from transformers import AutoModelForCausalLM
    torch.set_num_threads(3)
    cfg=json.loads((folder/"config.json").read_text())
    kind=cfg["model_type"]
    module=importlib.import_module("transformers.models."+kind+".modeling_"+kind)
    real=module.eager_attention_forward
    result={}
    def tapped(attn,q,k,v,*args,**kwargs):
        for key,tensor in zip(("q","k","v"),(q,k,v)):
            result[f"{key}{attn.layer_idx}"]=tensor[0].float().numpy().copy()
        return real(attn,q,k,v,*args,**kwargs)
    module.eager_attention_forward=tapped
    try:
        with torch.inference_mode():
            model=AutoModelForCausalLM.from_pretrained(folder,dtype=torch.bfloat16,
                                                       attn_implementation="eager",local_files_only=True).eval()
            logits=model(torch.tensor([ids]),use_cache=False).logits[0,-1]
            result["logits"]=logits.float().numpy().copy()
    finally:
        module.eager_attention_forward=real
    assert len(result)==3*cfg["num_hidden_layers"]+1,len(result)
    return result


def mlx(folder,ids):
    import mlx.core as mx
    from capture_native import Decoder
    mx.set_default_device(mx.gpu)
    dec=Decoder(folder)
    x=dec.weights["model.embed_tokens.weight"][mx.array(ids,dtype=mx.int32)]
    cos,sin=dec.factors(len(ids))
    result={}
    for layer in range(dec.layers):
        q,k,v=dec.operands(layer,x,cos,sin)
        x=dec.next_hidden(layer,x,q,k,v)
        mx.eval(x,q,k,v)
        for key,tensor in zip(("q","k","v"),(q,k,v)):
            result[f"{key}{layer}"]=np.asarray(tensor[0].astype(mx.float32)).copy()
    result["logits"]=np.asarray(dec.logits(x)[0].astype(mx.float32)).copy()
    return result


def original_qwen(folder,ids,repo):
    import mlx.core as mx
    from capture_native import Decoder,run,bits,digest
    sys.path.insert(0,str(repo/"scripts"))
    import capture_kv_fresh_continuations as fresh
    from capture_kv_decoder_traces import QwenAttentionInputs
    fresh.CAPTURE_LAYERS=tuple(range(28))
    fresh.QUERY_OFFSETS=tuple(range(4))
    native=Decoder(folder)
    original=QwenAttentionInputs(folder)
    gen,qs,hist=run(native,ids,4)
    anchor,term,traces=fresh.greedy(mx,original,ids)
    assert gen==anchor and term is None,(gen,anchor,term)
    hashes={}
    for i in range(28):
        k,v=hist[i]
        arrays=(np.asarray(mx.stack(qs[i])),bits(k[0].transpose(1,0,2)),bits(v[0].transpose(1,0,2)))
        assert all(np.array_equal(a,b) for a,b in zip(arrays,traces[i])),i
        hashes[str(i)]={name:digest(a) for name,a in zip(("q","k","v"),arrays)}
    return dict(input_ids=ids,generated_ids=gen,layer_operand_sha256_le_u16=hashes,all_arrays_bit_identical=True)


def compare(root):
    import importlib.metadata
    summary={"fixture":TEXT,"hf_backend":"PyTorch CPU, BF16, official Transformers eager attention",
             "torch":importlib.metadata.version("torch"),"transformers":importlib.metadata.version("transformers"),"models":{}}
    for k in MODELS:
        a=np.load(root/f"forward-mlx-{k}.npz",allow_pickle=False)
        b=np.load(root/f"forward-hf-{k}.npz",allow_pickle=False)
        assert set(a.files)==set(b.files)
        rel={}
        cos={}
        for name in a.files:
            x,y=a[name].astype("f8").ravel(),b[name].astype("f8").ravel()
            assert x.shape==y.shape
            rel[name]=float(np.linalg.norm(x-y)/np.linalg.norm(y))
            cos[name]=float(x.dot(y)/(np.linalg.norm(x)*np.linalg.norm(y)))
        top={backend:int(np.argmax(data["logits"])) for backend,data in (("mlx",a),("hf",b))}
        summary["models"][k]=dict(logit_top_1=top,logit_cosine=cos["logits"],
                                   relative_l2_by_operand=rel,cosine_by_operand=cos,
                                   min_attention_operand_cosine=min(v for name,v in cos.items() if name!="logits"),
                                   worst_attention_operand=max((rel[name],name) for name in rel if name!="logits"))
        print(k,top,cos["logits"],summary["models"][k]["min_attention_operand_cosine"])
    (root/"cross-backend.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("repo",type=Path)
    ap.add_argument("backend",choices=("hf","mlx","compare","anchor"))
    args=ap.parse_args()
    if args.backend=="compare":
        return compare(args.root)
    for model in MODELS:
        folder=args.root/"models"/model
        ids=Tokenizer.from_file(str(folder/"tokenizer.json")).encode(TEXT,add_special_tokens=False).ids
        if args.backend=="anchor":
            if model=="qwen2":
                result=original_qwen(folder,ids,args.repo)
                (args.root/"qwen2-original-anchor.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
            return
        out=args.root/f"forward-{args.backend}-{model}.npz"
        result=(hf if args.backend=="hf" else mlx)(folder,ids)
        np.savez(out,**result)
        del result
        gc.collect()
        print("fixture",model,args.backend,flush=True)

if __name__=="__main__":
    main()

