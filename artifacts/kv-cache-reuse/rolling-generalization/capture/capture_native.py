"""Capture full-stack causal BF16 operands during consecutive unmodified greedy decode."""
import argparse
import gc
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import sys
import time

import mlx.core as mx
import numpy as np


def fhash(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def digest(array):
    return hashlib.sha256(memoryview(array).cast("B")).hexdigest()


def atomic(path, writer):
    tmp=path.with_name("."+path.name+".part")
    with tmp.open("wb") as stream:
        writer(stream)
    tmp.replace(path)


def json_out(path, obj):
    atomic(path,lambda f:f.write((json.dumps(obj,sort_keys=True,indent=2)+"\n").encode()))


class Decoder:
    def __init__(self, folder):
        self.config = c = json.loads((folder/"config.json").read_text())
        self.kind=c["model_type"]
        self.layers=c["num_hidden_layers"]
        self.heads=c["num_attention_heads"]
        self.groups=c["num_key_value_heads"]
        self.dim=c.get("head_dim", c["hidden_size"]//self.heads)
        self.weights={}
        for file in sorted(folder.glob("*.safetensors")):
            shard=mx.load(str(file))
            if self.weights.keys() & shard.keys():
                raise ValueError("duplicate tensor across weight shards")
            self.weights.update(shard)
        assert self.dim==128 and c["hidden_act"]=="silu" and c["tie_word_embeddings"]
        assert self.kind in ("qwen2","qwen3","smollm3")
        assert not c["use_sliding_window"] and not c["attention_dropout"]
        assert c.get("rope_scaling") is None
        assert all(t.dtype==mx.bfloat16 for t in self.weights.values())
        self.rotary=c.get("no_rope_layers",[1]*self.layers)
        assert len(self.rotary)==self.layers
        assert self.kind!="smollm3" or c["layer_types"]==["full_attention"]*self.layers
        # This matches the original pinned Qwen2.5 capture's float32 trig pipeline.
        dims=np.arange(0,self.dim,2,dtype=np.float32)/self.dim
        self.inv_freq=np.float32(1.0)/np.float32(c["rope_theta"])**dims

    def factors(self, length):
        phase=np.arange(length,dtype=np.float32)[:,None]*self.inv_freq
        phase=np.concatenate((phase,phase),axis=-1)
        return mx.array(np.cos(phase)).astype(mx.bfloat16),mx.array(np.sin(phase)).astype(mx.bfloat16)

    def norm(self,x,name):
        wide=x.astype(mx.float32)
        unit=wide*mx.rsqrt(mx.mean(mx.square(wide),axis=-1,keepdims=True)+self.config["rms_norm_eps"])
        return unit.astype(mx.bfloat16)*self.weights[name+".weight"]

    def projection(self,x,name,heads):
        w=self.weights[name+".weight"].T
        if self.kind=="qwen2":
            y=mx.addmm(self.weights[name+".bias"],x,w)
        else:
            y=x@w
        return y.reshape(x.shape[0],heads,self.dim).transpose(1,0,2)[None]

    def operands(self,layer,x,cos,sin):
        base=f"model.layers.{layer}."
        a=base+"self_attn."
        z=self.norm(x,base+"input_layernorm")
        q=self.projection(z,a+"q_proj",self.heads)
        k=self.projection(z,a+"k_proj",self.groups)
        v=self.projection(z,a+"v_proj",self.groups)
        if self.kind=="qwen3":
            q,k=self.norm(q,a+"q_norm"),self.norm(k,a+"k_norm")
        if self.rotary[layer]:
            def rotate(t):
                left,right=mx.split(t,2,axis=-1)
                return t*cos+mx.concatenate((-right,left),axis=-1)*sin
            q,k=rotate(q),rotate(k)
        return q,k,v

    def next_hidden(self,layer,x,q,k,v):
        base=f"model.layers.{layer}."
        a=mx.fast.scaled_dot_product_attention(q,k,v,scale=self.dim**-0.5,mask="causal")
        merged=a[0].transpose(1,0,2).reshape(x.shape[0],self.heads*self.dim)
        x=x+merged@self.weights[base+"self_attn.o_proj.weight"].T
        y=self.norm(x,base+"post_attention_layernorm")
        gate=(y@self.weights[base+"mlp.gate_proj.weight"].T).astype(mx.float32)
        activation=(gate*mx.sigmoid(gate)).astype(mx.bfloat16)
        up=y@self.weights[base+"mlp.up_proj.weight"].T
        return x+(activation*up)@self.weights[base+"mlp.down_proj.weight"].T

    def logits(self,x):
        head=self.weights.get("lm_head.weight",self.weights["model.embed_tokens.weight"])
        return self.norm(x[-1:],"model.norm")@head.T


def bits(t):
    assert t.dtype==mx.bfloat16
    b=mx.contiguous(t.view(mx.uint16))
    mx.eval(b)
    return np.asarray(b,dtype="<u2")


def run(model, ids, steps):
    """Full-prefix prefill, then each saved query consumes the previous raw argmax."""
    n=len(ids)
    cos,sin=model.factors(n+steps)
    x=model.weights["model.embed_tokens.weight"][mx.array(ids,dtype=mx.int32)]
    history=[]
    for layer in range(model.layers):
        q,k,v=model.operands(layer,x,cos[:n],sin[:n])
        x=model.next_hidden(layer,x,q,k,v)
        mx.eval(x,k,v)
        history.append((k,v))
        if layer in (0,model.layers-1):
            print("prefill layer",layer+1,"/",model.layers,flush=True)
    next_id=int(mx.argmax(model.logits(x),axis=-1).item())
    queries=[[] for _ in range(model.layers)]
    generated=[]
    for offset in range(steps):
        generated.append(next_id)
        p=n+offset
        x=model.weights["model.embed_tokens.weight"][mx.array([next_id],dtype=mx.int32)]
        for layer in range(model.layers):
            q,k,v=model.operands(layer,x,cos[p:p+1],sin[p:p+1])
            old_k,old_v=history[layer]
            k=mx.concatenate((old_k,k),axis=2)
            v=mx.concatenate((old_v,v),axis=2)
            x=model.next_hidden(layer,x,q,k,v)
            qword=mx.contiguous(q[0,:,0,:].view(mx.uint16))
            mx.eval(x,k,v,qword)
            queries[layer].append(qword)
            history[layer]=(k,v)
        if offset < steps-1:
            next_id=int(mx.argmax(model.logits(x),axis=-1).item())
        if (offset+1)%64==0:
            print("decode",offset+1,"/",steps,flush=True)
    return generated,queries,history


def capture(root,model_key,case,decoder,pins):
    raw=root/"raw"/model_key/case
    raw.mkdir(parents=True,exist_ok=True)
    if (raw/"manifest.json").exists():
        return
    inputs=root/"inputs"/model_key/case
    spec=json.loads((inputs/"input.json").read_text())
    full_plan=json.loads((root/"inputs/manifest.json").read_text())
    assert spec in full_plan["cases"]
    ids=np.load(inputs/"prefill.npy",allow_pickle=False)
    n=spec["prefill_length"]
    steps=spec["requested_generated"]
    assert ids.dtype==np.dtype("<u4") and ids.shape==(n,) and digest(ids)==spec["prefill_sha256_le_u32"]
    assert fhash(inputs/"prefill.npy")==spec["prefill_npy_sha256"]
    assert n+steps==spec["nominal_context"]-64 and steps==384
    started=time.perf_counter()
    mx.reset_peak_memory()
    print("START",model_key,case,flush=True)
    generated,queries,history=run(decoder,ids,steps)
    tokens=np.concatenate((ids,np.asarray(generated,dtype="<u4")))
    positions=np.arange(n,len(tokens),dtype="<i8")
    token_path=raw/"token_ids.npy"
    atomic(token_path,lambda f:np.save(f,tokens,allow_pickle=False))
    operands,files={},{}
    for i in range(decoder.layers):
        k0,v0=history[i]
        q=np.asarray(mx.stack(queries[i]),dtype="<u2")
        assert q.flags.c_contiguous
        k,v=bits(k0[0].transpose(1,0,2)),bits(v0[0].transpose(1,0,2))
        assert q.shape==(steps,decoder.heads,decoder.dim)
        assert k.shape==v.shape==(n+steps,decoder.groups,decoder.dim)
        arrays=dict(q=q,k=k,v=v)
        for name,a in arrays.items():
            assert a.dtype==np.dtype("<u2") and a.flags.c_contiguous
            # Bound the working set of the finite-value audit.
            for start in range(0,len(a),4096):
                if np.any((a[start:start+4096]&0x7f80)==0x7f80):
                    raise FloatingPointError((case,i,name,start))
        operands[str(i)]={name:digest(a) for name,a in arrays.items()}
        archive=raw/f"layer_{i:02d}.npz"
        atomic(archive,lambda f:np.savez(f,**arrays,query_positions=positions))
        files[archive.name]=fhash(archive)
        queries[i]=history[i]=None
    stop=pins["generation_stop_token_ids"]
    if isinstance(stop,int):
        stop=[stop]
    eos_offsets=[i for i,t in enumerate(generated) if t in stop]
    row=dict(spec,**pins,device=mx.device_info()["device_name"],machine_architecture=platform.machine(),
             python=platform.python_version(),numpy=np.__version__,mlx=importlib.metadata.version("mlx"),
             macos=platform.mac_ver()[0],backend="MLX Metal, BF16 checkpoints; one full-prefix causal prefill and single-token exact raw-logit argmax forwards.",
             capture_script_sha256=fhash(Path(__file__)), frozen_inputs_sha256=fhash(root/"inputs/manifest.json"),
             capture_policy="Full 384 consumed greedy tokens; generation stop IDs recorded and fed back normally for fixed-length stress.",
             first_eos_offset=eos_offsets[0] if eos_offsets else None, stop_token_offsets=eos_offsets,
             pre_eos_call_count=eos_offsets[0] if eos_offsets else steps,terminal_token_id=generated[eos_offsets[0]] if eos_offsets else None,
             rope_policy="Unchanged checkpoint theta and per-layer rotary indicators; no scaling. Absolute positions above the configured maximum are extrapolation.",
             extrapolates_configured_max=len(tokens)>pins["config_max_position_embeddings"],
             generated_ids=generated,query_positions=positions.tolist(),length=len(tokens),token_file_sha256=fhash(token_path),
             token_ids_sha256_le_u32=digest(tokens),operand_sha256_le_u16=operands,layer_file_sha256=files,
             elapsed_seconds=round(time.perf_counter()-started,3),mlx_peak_active_bytes=mx.get_peak_memory())
    json_out(raw/"manifest.json",row)
    print("COMPLETE",model_key,case,row["elapsed_seconds"],fhash(raw/"manifest.json"),flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("cases",nargs="+",help="model/workload-nominal")
    args=ap.parse_args()
    assert mx.is_available(mx.gpu)
    mx.set_default_device(mx.gpu)
    mx.set_cache_limit(2*1024**3)
    previous=None
    for label in args.cases:
        key,case=label.split("/")
        if (args.root/"raw"/key/case/"manifest.json").exists():
            continue
        if previous!=key:
            decoder=None
            gc.collect()
            mx.clear_cache()
            folder=args.root/"models"/key
            pins=json.loads((folder/"pinned.json").read_text())
            for name,expected in pins["checkpoint_sha256"].items():
                assert fhash(folder/name)==expected,name
            decoder=Decoder(folder)
            assert (decoder.layers,decoder.heads,decoder.groups,decoder.dim)==tuple(pins[k] for k in ("layers","query_heads","kv_heads","dim"))
            previous=key
        capture(args.root,key,case,decoder,pins)
        gc.collect()
        mx.clear_cache()

if __name__=="__main__":
    main()

