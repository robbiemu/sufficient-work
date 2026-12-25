"""Stream candidate factors twice, without new candidate model calls."""
from dataclasses import fields
import io
import math
from time import perf_counter

import torch

import night_chunks as chunks
from night_direction import Tape, embedding_gram, row_gram
from night_score import evaluate, Block, Full
from night_guard import poll
from four_logic import MODES, REQUESTS, GROUPS, lists, compare


def question(folder,model,rows):
    t = perf_counter()
    full,info = evaluate(model,rows,True)
    after = perf_counter()
    gram = {}
    for k,feature in zip(MODES,(full.emb.readout,full),strict=True):
        gram[k] = torch.stack([feature.dot(feature.one(i)) for i in range(len(rows))]).tolist()
    assert len(full.blocks)==24
    checked = perf_counter()
    chunks.save(folder/"base.npz",dict(**chunks.embedding(full.emb),small=full.small))
    for i,b in enumerate(full.blocks):
        chunks.save(folder/f"layer-{i:02d}.npz",b.__dict__)
    return dict(gram=gram,gradient=info,eval_s=after-t,gram_s=checked-after,
                write_s=perf_counter()-checked)


def layer_query(folder,i):
    d = chunks.load(folder/f"layer-{i:02d}.npz")
    return Block(*(d[f.name] for f in fields(Block)))


def components(tape,queries):
    """The first five columns in Full.parts, plus the separate head contrast."""
    small = tape.small
    partial,head = [],[]
    for path in queries:
        q = chunks.load(path/"base.npz")
        e = chunks.unpack(q)
        for j in range(len(q["small"])):
            v = Full(e.one(j),q["small"][j:j+1],[])
            batches = [Full(emb,s,[]) for emb,s in zip(tape.emb,small,strict=True)]
            partial.append(torch.cat([g.parts(v) for g in batches]))
            head.append(torch.cat([g.emb.readout.dot(v.emb.readout) for g in batches]))
    p,h = torch.stack(partial,1),torch.stack(head,1)
    assert h.shape==(64,5) and p.shape==(64,5,5)
    return dict(base=p.tolist(),head=h.tolist())


def panel_dots(arrays,queries,i):
    """Use precisely the four-candidate shape and score each query separately."""
    query = [layer_query(q,i) for q in queries]
    qs = [g.one(j) for g in query for j in range(len(g.q))]
    assert len(qs)==5
    values = []
    for pos in range(0,64,4):
        block = Block(*(x[pos:pos+4] for x in arrays))
        values.append(torch.stack([block.dot(q) for q in qs],1))
    return torch.cat(values).tolist()


def masks_for(sets):
    # A missing matched group is never tested. A copy of the pool keeps a fixed shape.
    ids = [torch.tensor(sets[k] or sets["pool"],dtype=torch.long) for k in GROUPS]
    masks = torch.zeros((len(ids),64),dtype=torch.float64)
    for j,v in enumerate(ids):
        assert v.tolist()==sorted(set(v.tolist()))
        masks[j,v] = 1/len(v)
    return ids,masks


def shortcut(ids):
    # Maintain unnormalized sums. Each later group can use a signed difference
    # to one earlier sum, including the zero sum. Recompute the first three
    # means using the same row choices as the primary control.
    done = {-1:set()}
    ops = []
    for j,index in enumerate(ids):
        selection = set(index.tolist())
        if j<3:
            base = 1 if j==2 and selection==done[1] else -1
        else:
            base = min(done,key=lambda b:(len(selection^done[b]),b))
        add = sorted(selection-done[base])
        remove = sorted(done[base]-selection)
        signs = [1.]*len(add)+[-1.]*len(remove)
        ops.append((base,torch.tensor(add+remove,dtype=torch.long),
                    torch.tensor(signs,dtype=torch.float64)[:,None,None]))
        done[j] = selection
    return ops


def aggregates(x,dy,ids,ops):
    if x.size(2)>dy.size(2):
        x,dy = dy,x
    def selected(j,idx,z):
        return z if j==0 else z.index_select(0,idx)
    inputs = []
    for j,(base,idx,signs) in enumerate(ops):
        if len(idx):
            z = selected(j,idx,x).double()
            if j>=3:
                z.mul_(signs)
            inputs.append(z.flatten(0,1))
        else:
            inputs.append(None)
    total = torch.zeros((len(ids),len(ids)),dtype=torch.float64)
    for slab in dy.split(384,dim=2):
        sums,means = [],[]
        for j,(base,idx,signs) in enumerate(ops):
            if len(idx):
                b = selected(j,idx,slab)
                g = b.flatten(0,1).double().T @ inputs[j]
                if base>=0:
                    g.add_(sums[base])
            else:
                assert base>=0
                g = sums[base]
            sums.append(g)
            means.append(g / len(ids[j]))
        total += row_gram(means)
    return total


def controls(arrays,ids,ops):
    return sum(aggregates(arrays[x],arrays[y],ids,ops) for x,y in ((0,1),(2,3),(4,6),(7,5))).tolist()


def restore(tape,segments):
    assert len(segments)==16
    tape.sizes = [4]*16
    tape.digests = [[] for _ in range(24)]
    tape.widths = tuple(segments[0][0]["widths"])
    files = []
    for info,area in segments:
        assert tuple(info["widths"])==tape.widths and len(info["pairs"])==24
        for layer,(a,b) in zip(tape.digests,info["pairs"],strict=True):
            layer.append((bytes.fromhex(a),bytes.fromhex(b)))
        d = chunks.load(area/"others.npz")
        tape.emb.append(chunks.unpack(d))
        tape.small.append(d["small"])
        files.append(area/"factors")
    extent = 16*tape.emb[0].ids.size(1)*sum(tape.widths)
    assert all(f.stat().st_size==24*extent for f in files)
    tape.streams = [io.BytesIO() for _ in range(24)]
    return files,extent


def process_blocks(book,tape,model,files,size,name,fn):
    data = []
    assert len(model.model.layers)==24
    for i,layer in enumerate(model.model.layers):
        def produce(_):
            t = perf_counter()
            tape.streams[i].close()
            tape.streams[i] = chunks.layer_bytes(files,i,size)
            arrays = tape.layer(i,layer)
            mark = perf_counter()
            result = fn(arrays,i)
            del arrays
            return dict(value=result,read_s=mark-t,math_s=perf_counter()-mark)
        entry,_ = book.piece(f"{name}-{i:02d}",produce)
        data.append(entry)
    return [x["value"] for x in data],{k:sum(x[k] for x in data) for k in ("read_s","math_s")}


def compare_primary(panel,parts,gram):
    saved = panel["direction"]
    ae,re = 0.,0.
    for a,b in zip([*parts,gram],[*saved["parts"],saved["gram"]],strict=True):
        for i in range(3):
            for j in range(3):
                x,y = a[i][j],b[i][j]
                ae,re = max(ae,abs(x-y)),max(re,abs(x-y)/max(1.,abs(y)))
                assert math.isclose(x,y,rel_tol=1e-11,abs_tol=1e-10)
    return dict(max_abs=ae,max_scaled=re)


def replay(model,book,queries,segments,panel,query_labels):
    t = perf_counter()
    qpaths = [p for z,p in queries]
    qgram = {m:{n:z["gram"][m] for n,(z,p) in zip(REQUESTS,queries,strict=True)} for m in MODES}
    with Tape(0) as tape:
        files,size = restore(tape,segments)
        base = components(tape,qpaths)
        extra = perf_counter()-t
        nums,timing = process_blocks(book,tape,model,files,size,"dot",
                                      lambda arrays,i:panel_dots(arrays,qpaths,i))
        t = perf_counter()
        columns = torch.cat((torch.tensor(base["base"],dtype=torch.float64),
                             torch.tensor(nums,dtype=torch.float64).permute(1,2,0)),dim=2)
        assert columns.shape==(64,5,29)
        dots = dict(head=base["head"],full=columns.contiguous().sum(2).tolist())
        choices = lists(panel,dots,qgram,query_labels)
        select_s = perf_counter()-t
        poll()
        t = perf_counter()
        ids,masks = masks_for(choices["sets"])
        ops = shortcut(ids)
        small = masks @ torch.cat(tape.small).double()
        pieces = [embedding_gram(tape.emb,masks).tolist(),(small@small.T).tolist()]
        mask_s = perf_counter()-t
        updates,agg = process_blocks(book,tape,model,files,size,"mean",
                                      lambda arrays,i:controls(arrays,ids,ops))
        pieces.extend(updates)
    t = perf_counter()
    gram = sum(torch.tensor(a,dtype=torch.float64) for a in pieces).tolist()
    check = compare_primary(panel,pieces,gram)
    metrics = compare(choices["order"],gram)
    assert metrics["one_head"]["rank"]==panel["metrics"]["ranking"]
    assert metrics["one_label"]["rank"]==panel["metrics"]["label_only"]
    assert metrics["one_head"]["passed"]==panel["metrics"]["outcomes"]
    return dict(dots=dots,query_grams=qgram,choices=choices,compare_primary=check,
                parts=pieces,gram=gram,metrics=metrics,order=GROUPS,
                rows_per_group=[len(i) for i in ids],multiplied_rows=[len(z) for _,z,_ in ops],
                dots_timing=timing,means_timing=agg,components_s=extra,select_s=select_s,
                mask_s=mask_s,verify_s=perf_counter()-t,candidate_factor_bytes=24*16*size,
                digests_per_pass=2*24*16)
