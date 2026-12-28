"""Last two Q/K affine gradients along fixed output lines. No candidate tuning."""
from time import perf_counter
START = perf_counter()
import argparse
from hashlib import sha256
import json
import gzip
from pathlib import Path
import resource

from night_guard import poll
import keys as k
from keys import tr, c, ft, tp, p, np, torch
import get_steps
import late
import trajectory
from contrasts import MODULE_DIGEST

OUT = Path("receipts/lines")
LINES = ("offset","svd","control")


def capture(model,rows,loss):
    q = [[],[]]
    dq = [[],[]]
    handles = []
    heads = model.config.num_attention_heads

    def attach(j):
        def call(module,args,out):
            def take(x):
                return x.detach()[0].reshape(-1,heads,3,64)[:,:,0,16:].clone()
            q[j].append(take(out))
            def back(x):
                dq[j].append(take(x))
            out.register_hook(back)
        return call
    try:
        for j in range(2):
            layer = model.gpt_neox.layers[j-2]
            assert layer.attention.rotary_ndims==16
            handles.append(layer.attention.query_key_value.register_forward_hook(attach(j)))
        data, values = k.capture(model,rows,loss)
    finally:
        for h in handles:
            h.remove()
    lengths = [len(x["prefix"])+len(x[loss])-1 for x in rows]
    blocks = []
    for j in range(2):
        poll()
        x, dk = data[j]
        assert x.shape[:2]==dk.shape[:2] and x.shape[0]==68
        mask = torch.arange(x.shape[1])[None,:] < torch.tensor(lengths)[:,None]
        qj, d = torch.stack(q[j]), torch.stack(dq[j])
        assert qj.shape==d.shape==dk[...,16:].shape
        assert torch.count_nonzero(dk[~mask])==torch.count_nonzero(d[~mask])==0
        blocks.append((x,dk,qj,d,mask))
    return values,blocks


def basis(layer,j,h):
    z = layer.attention.query_key_value
    norm = layer.input_layernorm
    w = z.weight.detach().reshape(h,3,64,-1)[j,0,16:].double()
    b = z.bias.detach().reshape(h,3,64)[j,0,16:].double()
    u = w @ norm.bias.detach().double()+b
    z = w*norm.weight.detach().double()
    z -= z.mean(1,keepdim=True)
    inner = z @ z.T + torch.outer(u,u)
    vals, vec = torch.linalg.eigh(inner)
    assert vals[-1]>0
    u2 = u.square().sum().item()
    e = torch.eye(48,dtype=torch.double)[0]
    lines = torch.stack((u/u2**.5 if u2 else e,vec[:,-1],e))
    assert torch.max(abs(lines.square().sum(1)-1))<1e-12
    return lines,dict(offset_sq=u2, map_sq=float(z.square().sum()),
        gap=float((vals[-1]-vals[-2])/vals[-1]), leading=float(vals[-1]/vals.sum()),
        offset_alignment=float((lines[1]@lines[0])**2))


def energy(m):
    raw = m.diagonal(dim1=-2,dim2=-1)[...,:64].mean(-1)
    center = raw-m[...,:64,:64].mean((-1,-2))
    return torch.stack([raw,center]).tolist()


def gram(x,dk,q,dq,mask,layer,ref):
    poll()
    n,t,h,a = dk.shape
    assert a==64
    feat = torch.cat((x.double(),torch.ones(n,t,1,dtype=torch.double)),dim=2)
    totals = torch.zeros(7,n,n,dtype=torch.double)
    heads = []
    for j in range(h):
        poll()
        lines,info = basis(layer,j,h)
        f = dk[:,:,j].double()
        v = q[:,:,j][mask].double()
        info["observed"] = float(v.square().sum())
        info["signal"] = ((v@lines.T).square().sum(0)/info["observed"]).tolist()
        tail = f[...,16:]
        info["sum_ratio"] = float(tail.sum(1).norm()/tail.norm()) if torch.count_nonzero(tail) else None
        key = torch.bmm(f.transpose(1,2),feat)
        projected = []
        for y in (tail,dq[:,:,j].double()):
            compact = torch.bmm((y@lines.T).transpose(1,2),feat)
            projected.extend(ft.dense_gram(compact[:,i]) for i in range(3))
        matrix = torch.stack([ft.dense_gram(key),*projected])
        matrix = .5*(matrix+matrix.mT)
        if ref is not None:
            d = matrix[0].diagonal().numpy()**.5
            assert min(d)>0
            info["old_error"] = float(np.max(np.abs(matrix[0].numpy()-ref[j])/np.outer(d,d)))
            assert info["old_error"]<1e-10
        totals += matrix
        info["energies"] = energy(matrix)
        heads.append(info)
    return totals.numpy(),heads


def one(model,name,key,loss,source,code,pin):
    poll(force=True)
    real = name.startswith("step")
    stem = f"{name}-{key}"+("-"+loss if real else "")
    file = OUT/(stem+".json.gz")
    ref = Path("receipts")/source/file.name
    ref_hash = sha256(ref.read_bytes()).hexdigest()
    if file.exists():
        prev = json.loads(gzip.decompress(file.read_bytes()))
        assert prev["code"]==code and prev["pin"]==pin and prev["reference"]==ref_hash
        return
    start = perf_counter()
    old, g = p.read(ref)
    assert old["key"]==key and old["ids"]==list(range(68))
    if real:
        assert old["loss"]==loss and old["checkpoint"]["pin"]==pin
    rows = ft.panel(key) if real else tr.record(key)
    values, data = capture(model,rows,loss)
    assert values==old["losses"]
    t = perf_counter()
    link = None
    check = [None,None]
    if name=="step143000" or not real:
        path = Path("receipts/keys")/(f"{key}-{loss}.json.gz" if real else file.name)
        original = path.read_bytes()
        link = sha256(original).hexdigest()
        z = json.loads(gzip.decompress(original))
        assert z["key"]==key and z["loss"]==loss and z["types"][0]=="all"
        check = np.empty((2,model.config.num_attention_heads,68,68))
        a = np.triu_indices(68)
        check[...,*a] = check[...,a[1],a[0]] = np.asarray(z["grams"])[:,:,0]
    matrices,stats,gaps = [],[],[]
    for j in range(2):
        z,stats_j = gram(*data[j],model.gpt_neox.layers[j-2],check[j])
        whole = g[-4+2*j]
        gap = min(np.linalg.eigvalsh(b)[0] for b in [
            whole-z[0]-z[4+i] for i in range(3)]+[z[0]-z[1+i] for i in range(3)])
        gaps.append(float(gap/np.trace(whole)))
        assert np.isfinite(z).all() and gaps[-1]>=-1e-10
        matrices.append(c.pack(z))
        stats.append(stats_j)
    details = dict(name=name, key=key, loss=loss, source=source, pin=pin, code=code,
            lines=LINES, stats=stats, grams=matrices, depth=ft.DEPTH,
            reference=ref_hash, key_reference=link, floor=gaps,
            capture=t-start, check=perf_counter()-t)
    blob = gzip.compress(tr.wire(details),compresslevel=5,mtime=0)
    tmp = file.with_suffix(".part")
    tmp.write_bytes(blob)
    tmp.rename(file)
    c.log(file=stem, sha256=sha256(blob).hexdigest(), elapsed=perf_counter()-start,
          peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("tag",choices=("matched","70","160"))
    parser.add_argument("begin",type=int,nargs="?",default=0)
    parser.add_argument("end",type=int,nargs="?",default=88)
    a = parser.parse_args()
    poll(force=True)
    import transformers.models.gpt_neox.modeling_gpt_neox as impl
    assert sha256(Path(impl.__file__).read_bytes()).hexdigest()==MODULE_DIGEST
    OUT.mkdir(exist_ok=True)
    code = tr.provenance(("keys.py","key_lines.py","paths.py","attention.py","evaluate.py",
        "trajectory.py","get_steps.py","pythia.json","late.py","late.json","draws.json"))
    if a.tag!="matched":
        model = tr.load(a.tag)
        c.log(setup=perf_counter()-START)
        for key in tp.keys(1)[a.begin:a.end]:
            one(model,a.tag,key,"response","transfer",code,a.tag)
        return
    model = ft.checkpoint()
    c.log(setup=perf_counter()-START)
    early = get_steps.pins
    for i,name in enumerate([*reversed(early()),*late.pins()]):
        if i*8>=a.end or (i+1)*8<=a.begin:
            continue
        get_steps.pins = trajectory.pins = early if i<5 else late.pins
        desc = trajectory.substitute(model,name)
        c.log(loaded=name, setup=desc["elapsed"])
        for j,(key,loss) in enumerate(p.tasks(3)[16:]):
            if a.begin<=i*8+j<a.end:
                one(model,name,key,loss,"trajectory" if i<5 else "late",code,desc["pin"])


if __name__=="__main__":
    assert __debug__
    main()
