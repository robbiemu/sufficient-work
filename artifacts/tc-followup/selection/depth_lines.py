"""All-layer line contractions in one backward pass per example, frozen parameters."""
from time import perf_counter
START = perf_counter()
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import resource

from night_guard import poll
import key_lines as kl
from key_lines import tr, c, tp, ft, p, np, torch
from fresh_prepare import record, KINDS, OUTPUT

OUT = Path("receipts/depth")
NAMES = ("key","control","query")


def axes(model):
    h = model.config.num_attention_heads
    metadata,lines = [],[]
    for layer in model.gpt_neox.layers:
        poll()
        assert layer.attention.rotary_ndims==16
        blocks,info = zip(*(kl.basis(layer,j,h) for j in range(h)))
        metadata.append(info)
        lines.append(torch.stack(blocks)[:,1].contiguous())
    return lines,metadata


def capture(model,rows,directions,losses):
    h = model.config.num_attention_heads
    storage = [[] for _ in directions]
    errors = []
    hooks = []

    def attach(j):
        u = directions[j]

        def call(module,args,out):
            assert module.bias is not None
            activations = args[0].detach()[0].double()
            t = activations.shape[0]
            x = torch.cat((activations,torch.ones((t,1),dtype=torch.double)),dim=1)

            def back(d):
                both = d.detach()[0].reshape(t,h,3,64)[:,:,:2,16:].double()
                assert both.shape==(t,h,2,48)
                projected = (both*u[None,:,None,:]).sum(-1)
                # Each line retains all input coordinates including the bias.
                z = torch.stack((projected[...,1],both[:,:,1,0],projected[...,0]))
                result = z.reshape(3*t,h).view(3,t,h).transpose(1,2) @ x
                if len(storage[j]) in (0,67):
                    # Direct parameter gradients for the first head, both affine maps.
                    for i,index in enumerate((2,0)):
                        ref = (both[:,0,i,:].T @ x).T @ u[0]
                        err = (result[index,0]-ref).norm()/max(1.,float(ref.norm()))
                        errors.append(float(err))
                        assert err<1e-10
                storage[j].append(result)
            out.register_hook(back)
        return call

    try:
        for j,layer in enumerate(model.gpt_neox.layers):
            hooks.append(layer.attention.query_key_value.register_forward_hook(attach(j)))
        for i,row in enumerate(rows):
            poll()
            ids,ix,target = ft.inputs(row,"response")
            x = model.gpt_neox.embed_in(ids).detach().requires_grad_()
            last = model.gpt_neox(inputs_embeds=x,use_cache=False).last_hidden_state
            logits = model.lm_head(last[0].index_select(0,ix))
            value = ft.F.cross_entropy(logits,target,ignore_index=-100,reduction="mean")
            assert float(value.detach())==losses[i]
            value.backward()
    finally:
        for hook in hooks:
            hook.remove()
    assert all(len(x)==68 for x in storage) and len(errors)==4*ft.DEPTH
    parts = []
    for layer in storage:
        poll()
        z = torch.stack(layer)
        parts.append(torch.stack([ft.dense_gram(z[:,i]) for i in range(3)]))
    out = torch.stack(parts)
    assert torch.isfinite(out).all()
    return (.5*(out+out.mT)).numpy(),max(errors)


def one(model,tag,task,directions,code):
    poll(force=True)
    fresh = task in KINDS
    stem = f"{tag}-{task}"
    dest = OUT/(stem+".json.gz")
    path = Path("receipts/fresh")/(stem+"-reference-reference.json.gz") if fresh else tr.FOLDER/dest.name
    ref = sha256(path.read_bytes()).hexdigest()
    if dest.exists():
        z = json.loads(gzip.decompress(dest.read_bytes()))
        assert z["reference"]==ref and z["code"]==code and z["task"]==task
        return
    t = perf_counter()
    baseline,g = p.read(path)
    assert baseline["key"]==task and baseline["model"]==tag
    assert baseline["ids"]==list(range(68))
    rows = record(task) if fresh else tr.record(task)
    a = perf_counter()
    blocks,err = capture(model,rows,directions,baseline["losses"])
    b = perf_counter()
    gaps = []
    for i,(w,control,q) in enumerate(blocks):
        group = g[3+2*i]
        gap = min(np.linalg.eigvalsh(group-w-q)[0],np.linalg.eigvalsh(group-control)[0])
        gaps.append(float(gap/np.trace(group)))
        assert gaps[-1]>=-1e-10
    z = dict(tag=tag,task=task,fresh=fresh,code=code,names=NAMES,reference=ref,
             grams=[c.pack(v) for v in blocks],gaps=gaps,error=err,
             setup=a-t,collect=b-a,check=perf_counter()-b)
    blob = gzip.compress(tr.wire(z),compresslevel=5,mtime=0)
    tmp = dest.with_suffix(".part")
    tmp.write_bytes(blob)
    tmp.rename(dest)
    c.log(name=stem,elapsed=perf_counter()-t,error=err,sha256=sha256(blob).hexdigest(),
          peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("model",choices=tp.MODELS)
    parser.add_argument("begin",type=int)
    parser.add_argument("end",type=int)
    args = parser.parse_args()
    poll(force=True)
    model = tr.load(args.model)
    OUT.mkdir(exist_ok=True)
    code = tr.provenance(("depth_lines.py","key_lines.py","keys.py","paths.py","attention.py",
        "evaluate.py","trajectory.py","get_steps.py","late.py","fresh_prepare.py","fresh.json",
        "fresh-draws.json"))
    code["fresh-inputs.json"] = sha256(OUTPUT.read_bytes()).hexdigest()
    t = perf_counter()
    directions,stats = axes(model)
    meta = tr.wire(dict(model=args.model,code=code,stats=stats))
    path = OUT/(args.model+".json")
    if path.exists():
        assert path.read_bytes()==meta
    else:
        with path.open("xb") as f:
            f.write(meta)
    code["line-statistics"] = sha256(meta).hexdigest()
    c.log(prepare=t-START,params=perf_counter()-t)
    tasks = list(KINDS)+tp.keys()[4:]
    assert len(tasks)==16
    for key in tasks[args.begin:args.end]:
        one(model,args.model,key,directions,code)


if __name__=="__main__":
    assert __debug__
    main()
