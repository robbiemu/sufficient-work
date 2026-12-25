"""Small dense test of scoring, interruption recovery and the four-query check."""
from contextlib import ExitStack
from hashlib import sha256
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace as Bunch
from unittest.mock import patch

import torch
import night_four as four
import night_direction as nd
import night_metrics as metrics
from night_score import Head,Embedding,Block,Full


def dense(g):
    assert len(g.small)==1
    e = g.emb
    out = e.readout.residual[0].double()[:,None]*e.readout.h[0].double()[None,:]
    merged = out.clone()
    for j,k in enumerate(e.ids[0]):
        merged[k] += e.dx[0,j].double()
    arrays = [merged.flatten(),g.small.flatten().double()]
    for b in g.blocks:
        for x,y in ((b.q,b.dq),(b.o,b.do),(b.u,b.du),(b.v,b.dv)):
            arrays.append((y[0].double().T @ x[0].double()).flatten())
    return dict(head=out.flatten(),full=torch.cat(arrays))


def experiment(folder):
    torch.manual_seed(1482)
    def linear(n,m):
        return torch.nn.Linear(n,m,bias=False).requires_grad_(False)
    mlp = Bunch(gate_proj=linear(3,5),up_proj=linear(3,5),down_proj=linear(5,3),
                act_fn=torch.nn.functional.silu)
    model = Bunch(model=Bunch(layers=[Bunch(mlp=mlp)]*24))
    h = torch.randn(68,3)
    r = torch.randn(68,9)
    ids = torch.randint(9,(68,4))
    small = torch.randn(68,7)
    x,y = torch.randn(68,4,3),torch.randn(68,4,3)
    rows = [(ids[i].tolist(),(i*i+3*(i//2))%4,4,[i]) for i in range(68)]
    repeated = []
    def evaluate(model,sample,full):
        indices = [v[-1][0] for v in sample]
        repeated.append((tuple(indices),full))
        hp = Head(h[indices],r[indices])
        if not full:
            return hp,dict(count=len(indices))
        u,dv = x[indices],y[indices]
        du,v = nd.recover(mlp,u,dv)
        emb = Embedding(ids[indices],dv,hp)
        layers = [Block(u*(j+1)/24,dv,u,dv*(24-j)/24,u,dv,du,v) for j in range(24)]
        return Full(emb,small[indices],layers),dict(count=len(indices))

    paper = rows[:1]+rows[4:]
    staged = folder/"partial"
    staged.mkdir()
    jp,curr = four.chunks,four.current
    with ExitStack() as stack:
        for obj,name,kind in ((jp,"FOLDER",staged),(jp,"Journal",curr.Current),(jp,"fetch_query",curr.query),
                              (four.primary,"source",lambda:{"toy":"test"}),(four.primary,"evaluate",evaluate),
                              (four.stream,"evaluate",evaluate),(four.keep.shutil,"disk_usage",lambda _:Bunch(free=1<<40))):
            stack.enter_context(patch.object(obj,name,kind))
        for obj in (jp,nd,four.primary,four.stream):
            stack.enter_context(patch.object(obj,"poll",return_value=None))
        ref,h0,f0 = four.primary.measure(model,paper,"head")
        repeated.clear()
        points = 0
        def with_stop():
            nonlocal points
            if points==10:
                raise SystemExit(75)
            points += 1
        with patch.object(jp,"poll",with_stop):
            try:
                jp.measure(model,paper,"head")
            except SystemExit as exc:
                assert exc.code==75
            else:
                raise AssertionError("no interruption")
        trial,h1,f1 = jp.measure(model,paper,"head")
        assert h0==h1 and f0==f1 and len(repeated)==35
        assert [x["mode"] for x in trial["chunks"]["repeated_now"]]==["head"]
        assert trial["direction"]["parts"]==ref["direction"]["parts"]
        labels = [row[1] for row in paper]
        draws = dict(order=list(range(64)),pairs=[[j,j+20] for j in range(16)])
        trial.update(stage="final",idx=0,first="head",run=dict(source=four.primary.source()),
                     labels=labels,inputs=four.describe(paper),
                     metrics=metrics.evaluate(h1,f1,labels,draws,trial["direction"]["centered"]))
        dest = folder/"final-00.json"
        four.keep.retain(dest,trial)
        certificate = json.loads(dest.read_bytes())
        assert certificate["retention"]["kept"]
        repeated.clear()
        code = dict(toy="test")
        p = sha256(dest.read_bytes()).hexdigest()
        passed = 0
        def stop_once():
            nonlocal passed
            if passed==39:
                raise SystemExit(75)
            passed += 1
        with patch.object(jp,"poll",stop_once):
            try:
                four.trial(model,rows,certificate,p,code)
            except SystemExit as exc:
                assert exc.code==75
            else:
                raise AssertionError("missed secondary stop")
        result = four.trial(model,rows,certificate,p,code)
        assert repeated==[((0,),True),((0,1,2,3),True)]
        # Explicit gradient vectors for the original physical batches.
        explicit = []
        for j in range(0,68,4):
            g,_ = evaluate(model,rows[j:j+4],True)
            explicit.extend(dense(g.one(i)) for i in range(4))
        q0 = dense(evaluate(model,rows[:1],True)[0])
        groups = result["choices"]["sets"]
        for mode in ("head","full"):
            mat = torch.stack([x[mode] for x in explicit])
            query = torch.vstack([q0[mode],mat[:4]])
            got = torch.tensor(result["dots"][mode],dtype=torch.float64)
            torch.testing.assert_close(got,mat[4:] @ query.T,atol=1e-9,rtol=1e-11)
            for name,q in (("one",q0[mode]),("four",query[1:].mean(0))):
                score = torch.nn.functional.cosine_similarity(mat[4:],q[None,:]).tolist()
                assert metrics.order(score)==result["choices"]["order"][name+"_"+mode]
                assert max(abs(a-b) for a,b in zip(score,result["choices"]["scores"][mode][name],strict=True))<1e-11
        means = torch.stack([mat[4:][groups[key]].mean(0) for key in result["order"]])
        gram = means@means.T
        torch.testing.assert_close(gram,torch.tensor(result["gram"],dtype=torch.float64),atol=1e-9,rtol=1e-11)
        for name,value in result["metrics"].items():
            a,b = (result["order"].index(k) for k in (name,name.split("_")[0]+"_full"))
            for center in (False,True):
                v = means[a]-means[0]*int(center)
                w = means[b]-means[0]*int(center)
                val = float(v@w)/math.sqrt(float(v@v)*float(w@w))
                assert abs(val-value["centered" if center else "raw"])<1e-11
        assert result["compare_primary"]["max_scaled"]<1e-11
        print("canonical scores and 26 Grams reproduced with one recharged query")
        print("retained candidate round trip, two fresh calls, interrupted secondary replay")
        print("4 dense orders, 640 gradient dots, 64 group inner products and 8 directions agree")
        print("rows touched",result["multiplied_rows"],"full groups",result["rows_per_group"])
        for a,b in ((3,401),(397,4)):
            left,right = torch.randn(64,2,a),torch.randn(64,2,b)
            sets = [list(range(64)),list(range(16)),list(range(16)),list(range(3,19)),
                    list(range(2,18)),list(range(6,22)),list(range(57)),list(range(3,12))]
            ids,masks = four.stream.masks_for(dict(zip(result["order"],sets,strict=True)))
            ops = four.stream.shortcut(ids)
            assert any((signs<0).any() for base,v,signs in ops)
            outer = torch.bmm(right.transpose(1,2).double(),left.double()).flatten(1)
            means = masks @ outer
            actual = four.stream.aggregates(left,right,ids,ops)
            torch.testing.assert_close(actual,means@means.T,atol=1e-9,rtol=1e-11)
        print("signed sum differences, duplicate sets and both slab orientations agree")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    with TemporaryDirectory() as tmp:
        experiment(Path(tmp).resolve())
