"""Restart at a completed query, candidate batch or direction block.

The guard, score primitives, folded comparison and decision functions are
unchanged. Only completed, same-input work with a matching digest is reused.
A load stop costs all unfinished work. Only private temporary files are used.
"""
from dataclasses import fields
import io
import json
import os
from pathlib import Path
import shutil
from tempfile import mkdtemp
from time import perf_counter

import numpy as np
import torch

import night_direction as direct
from night_data import digest, dump, fingerprint
from night_guard import poll
import night_panel as engine
from night_score import Embedding, Head, Full, Block

FOLDER = Path.cwd().resolve()/"partial"
DRIVER = digest(__file__)
LIVE = {}


def discard_private_cache(path):
    """Flush only our own new regular file, then request cache eviction on Linux."""
    if hasattr(os, "posix_fadvise") and hasattr(os,"fdatasync"):
        with path.open("rb+") as f:
            os.fdatasync(f.fileno())
            os.posix_fadvise(f.fileno(),0,0,os.POSIX_FADV_DONTNEED)


class Journal:
    def __init__(self, enc, first):
        self.key = fingerprint(dict(rows=enc, first=first, source=engine.source(), chunks=DRIVER))
        self.root = FOLDER/("chunks-"+self.key)
        self.root.mkdir(mode=0o700,exist_ok=True)
        assert self.root.resolve() == self.root and not (self.root.stat().st_mode & 0o077)
        self.portions = {}

    def piece(self, name, make):
        poll()
        marker = self.root/name
        start = perf_counter()
        resumed = marker.exists()
        if not resumed:
            area = Path(mkdtemp(dir=self.root, prefix="slice-"))
            info = make(area)
            files = {}
            for path in sorted(area.iterdir()):
                files[path.name] = digest(path)
                discard_private_cache(path)
            charged = perf_counter()-start
            dump(area/"index",dict(key=self.key,name=name,info=info,files=files,seconds=charged))
            dump(area/"ready",dict(area=area.name,sha256=digest(area/"index")))
            os.link(area/"ready",marker)
        ptr = json.loads(marker.read_bytes())
        folder = (self.root/ptr["area"]).resolve(strict=True)
        assert folder.parent == self.root and folder.name.startswith("slice-")
        idx = folder/"index"
        assert idx.resolve() == idx and digest(idx) == ptr["sha256"]
        data = json.loads(idx.read_bytes())
        assert data["key"] == self.key and data["name"] == name and name not in self.portions
        for fn,h in data["files"].items():
            path = folder/fn
            assert path.parent == folder and path.resolve(strict=True) == path and digest(path) == h
            discard_private_cache(path)
        self.portions[name] = dict(earlier=resumed, seconds=data["seconds"], digest=ptr["sha256"],
                                   current_s=perf_counter()-start)
        return data["info"],folder

    def record(self):
        return dict(source=DRIVER,key=self.key,parts=self.portions,
                    carried_s=sum(v["seconds"] for v in self.portions.values() if v["earlier"]))


def embedding(e):
    return dict(ids=e.ids,dx=e.dx,h=e.readout.h,r=e.readout.residual)


def unpack(d):
    return Embedding(d["ids"],d["dx"],Head(d["h"],d["r"]))


def save(path, arrays):
    np.savez(path,**{k:x.detach().numpy() for k,x in arrays.items()})


def load(path):
    with np.load(path,allow_pickle=False) as data:
        return {k:torch.from_numpy(data[k]) for k in data.files}


def fetch_query(book, model, enc, full):
    def make(area):
        start = perf_counter()
        q,norm,times = engine.query(model,enc,full)
        elapsed = perf_counter()-start
        if full:
            a = dict(**embedding(q.emb),small=q.small)
            assert len(q.blocks) == 24
            for i,b in enumerate(q.blocks):
                for field in fields(Block):
                    a[f"{i}.{field.name}"] = getattr(b,field.name)
        else:
            a = dict(h=q.h,r=q.residual)
        save(area/"query.npz",a)
        return dict(query=times,elapsed=elapsed)
    info,folder = book.piece(("full" if full else "head")+"-query",make)
    d = load(folder/"query.npz")
    if full:
        blocks = [Block(*(d[f"{i}.{f.name}"] for f in fields(Block))) for i in range(24)]
        q = Full(unpack(d),d["small"],blocks)
    else:
        q = Head(d["h"],d["r"])
    norm = q.dot(q)
    assert norm.item() == info["query"]["norm2"] > 0
    return q,norm,info


def score_batch(model, enc, full, q, qnorm, group, folder):
    folded = [] if full else None
    with direct.Tape(0) as tape:
        if full:
            # There is one batch. All the layer payloads have the same size.
            tape.streams = [(folder/"factors").open("xb")]*24
            tape.digests = [[] for _ in range(24)]
        start = perf_counter()
        entries, samples = engine.batches(model,enc,q,qnorm,group,full,tape if full else None,folded)
        elapsed = perf_counter()-start
        assert len(samples)==1 and samples[0]["scored"]==group
        info = dict(rows=[entries[i] for i in group],sample=samples[0],elapsed=elapsed,folded=folded)
        if full:
            assert tape.sizes == [4]
            save(folder/"others.npz",dict(**embedding(tape.emb[0]),small=tape.small[0]))
            pairs = [[a.hex(),b.hex()] for [(a,b)] in tape.digests]
            info.update(widths=tape.widths,write_s=tape.write_s,pairs=pairs)
    return info


def pass_scores(book, model, enc, full, segments):
    key = "full" if full else "head"
    q,qnorm,qc = fetch_query(book,model,enc,full)
    rows,samples = [],[]
    folded = [] if full else None
    elapsed = qc["elapsed"]
    for j in range(16):
        group = list(range(4*j,4*j+4))
        info, area = book.piece(f"{key}-{j:02d}",lambda a:score_batch(model,enc,full,q,qnorm,group,a))
        assert info["sample"]["scored"] == group
        elapsed += info["elapsed"]
        rows.extend(info["rows"])
        samples.append(info["sample"])
        if full:
            folded.extend(info["folded"])
            segments.append((info,area))
    start = perf_counter()
    values = [r[2] for r in rows]
    ranking = engine.order(values)
    del q
    elapsed += perf_counter()-start
    extra = sum(s["audit"] for s in samples)
    return (dict(query=qc["query"],samples=samples,rows=rows,order=ranking,
                 elapsed_s=elapsed,audit_s=extra,selection_s=elapsed-extra), values, folded)


def layer_bytes(paths, i, size):
    data = io.BytesIO()
    for p in paths:
        with p.open("rb") as f:
            f.seek(i*size)
            b = f.read(size)
            assert len(b) == size
            data.write(b)
    return data


def finish(book, model, segments, first, second):
    """One fresh arithmetic pass per part, including on a later invocation."""
    n = 64
    assert len(segments)==16 and len(set(first))==len(set(second))==len(first)==len(second)==16
    sets = [torch.arange(n),torch.tensor(sorted(first)),torch.tensor(sorted(second))]
    masks = torch.zeros(3,n,dtype=torch.float64)
    for row,idx in zip(masks,sets,strict=True):
        row[idx] = 1./len(idx)
    with direct.Tape(0) as tape:
        tape.sizes = [4]*16
        tape.digests = [[] for _ in range(24)]
        tape.widths = tuple(segments[0][0]["widths"])
        files = []
        for info,area in segments:
            assert tuple(info["widths"]) == tape.widths and len(info["pairs"])==24
            for layer,(a,b) in zip(tape.digests,info["pairs"],strict=True):
                layer.append((bytes.fromhex(a),bytes.fromhex(b)))
            tape.write_s += info["write_s"]
            d = load(area/"others.npz")
            tape.emb.append(unpack(d))
            tape.small.append(d["small"])
            files.append(area/"factors")
        extent = 4*4*tape.emb[0].ids.size(1)*sum(tape.widths)
        assert all(f.stat().st_size==24*extent for f in files)
        def base(_):
            start = perf_counter()
            small = masks @ torch.cat(tape.small).double()
            parts = [direct.embedding_gram(tape.emb,masks),small@small.T]
            return dict(parts=[x.tolist() for x in parts],elapsed=perf_counter()-start)
        info,_ = book.piece("base",base)
        elapsed = info["elapsed"]
        parts = [torch.tensor(x,dtype=torch.float64) for x in info["parts"]]
        read_s,gemm_s = 0.,0.
        tape.streams = [io.BytesIO() for _ in range(24)]
        for i,layer in enumerate(model.model.layers):
            def step(_):
                start = perf_counter()
                tape.streams[i].close()
                tape.streams[i] = layer_bytes(files,i,extent)
                arrays = tape.layer(i,layer)
                mark = perf_counter()
                gram = sum(direct.aggregate(arrays[x],arrays[y],sets)
                           for x,y in [(0,1),(2,3),(4,6),(7,5)])
                del arrays
                return dict(part=gram.tolist(),read=mark-start,gemm=perf_counter()-mark)
            info,_ = book.piece(f"gram-{i:02d}",step)
            read_s += info["read"]
            gemm_s += info["gemm"]
            parts.append(torch.tensor(info["part"],dtype=torch.float64))
        gram = sum(parts)
        return dict(raw=direct.cosine(gram,False),centered=direct.cosine(gram,True),gram=gram.tolist(),
                    parts=[p.tolist() for p in parts],stored_bytes=len(files)*24*extent,
                    write_s=tape.write_s,recover_s=read_s,gemm_s=gemm_s,finish_s=elapsed+read_s+gemm_s,
                    fingerprints=2*len(tape.sizes)*len(tape.streams))


def measure(model,enc,first):
    book = Journal(enc,first)
    trial,values,segments = {},{},[]
    for k in (first,"head" if first=="full" else "full"):
        trial[k],values[k],folded = pass_scores(book,model,enc,k=="full",segments)
        if k=="full":
            control = folded
    if control!=values["head"]:
        raise ArithmeticError("head replay differs")
    trial["direction"] = finish(book,model,segments,trial["head"]["order"][:16],trial["full"]["order"][:16])
    trial["chunks"] = book.record()
    LIVE[book.key] = book.root
    return trial,values["head"],values["full"]


def complete(path,record):
    dump(path,record)
    if "chunks" in record:
        key = record["chunks"]["key"]
        root = LIVE.pop(key)
        assert root==FOLDER/("chunks-"+key) and root.resolve()==root
        shutil.rmtree(root)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    FOLDER.mkdir(mode=0o700,exist_ok=True)
    assert FOLDER.resolve()==FOLDER and not FOLDER.stat().st_mode & 0o077
    engine.measure = measure
    engine.dump = complete
    engine.main()
