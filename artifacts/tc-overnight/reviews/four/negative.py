"""Boundary cases for private journals, cosine normalization and tiny directions."""
import io
import json
from contextlib import redirect_stdout
from copy import deepcopy
from math import isclose, sqrt
from types import SimpleNamespace
from unittest.mock import patch

import torch

import four_logic as logic
import four_stream as stream
import night_chunks as chunks
import night_current as current
import night_direction as direction
import night_four as four
import night_keep as keep
from night_score import Embedding, Head


def refused(fn, reason=AssertionError):
    try:
        fn()
    except reason:
        return
    raise AssertionError("expected a rejection")


def damage(root, marker, filename, attempt):
    folder = root/json.loads((root/marker).read_bytes())["area"]
    p = folder/filename
    original = p.read_bytes()
    try:
        p.write_bytes(original[:-1] + bytes([original[-1]^1]))
        refused(attempt)
    finally:
        p.write_bytes(original)


def corruptions(model, rows, p, c):
    bank = rows[:1]+rows[4:]
    first = chunks.FOLDER/("chunks-"+p["chunks"]["key"])
    second = chunks.FOLDER/("chunks-"+c["journal"]["key"])
    def read():
        return four.read_candidates(bank, p)
    def replay():
        return four.trial(model, rows, p, c["canonical"], c["run"]["source"])
    damage(first,"full-07","factors",read)
    damage(first,"full-09","others.npz",read)
    damage(second,"query-4","layer-23.npz",replay)
    damage(second,"dot-14","index",replay)
    damage(second,"mean-07","index",replay)
    assert replay()["metrics"] == c["metrics"]
    changed = deepcopy(p)
    changed["chunks"]["parts"]["full-01"]["digest"] = "0"*64
    refused(lambda:four.read_candidates(bank, changed))
    for key in ("head","full"):
        changed = deepcopy(p)
        changed[key]["rows"][3][2] += 0.01
        refused(lambda:four.read_candidates(bank, changed))
        changed = deepcopy(p)
        changed[key]["order"].reverse()
        refused(lambda:logic.lists(changed,c["dots"],c["query_grams"],c["query_labels"]), ArithmeticError)
    altered = deepcopy(c["parts"])
    altered[-1][1][2] += 1.0
    refused(lambda:stream.compare_primary(p,altered,c["gram"]))
    print("Five damaged files, stale segment digest, two changed scores, two changed orders and altered common Gram refused.")


def caps(folder):
    folder.mkdir()
    with patch.object(chunks, "FOLDER",folder), patch.object(chunks,"LIVE",{}), patch.object(keep,"CAP",10):
        trials = [(2,10,0,False),(6,11,0,True),(4,11,6,True),(1,11,10,False)]
        for i,(size,free,previous,accept) in enumerate(trials):
            name = str(i)
            root = folder/("chunks-"+name)
            root.mkdir()
            (root/"data").write_bytes(bytes(size))
            chunks.LIVE[name] = root
            p = dict(stage="final",idx=i,chunks=dict(key=name,current=current.DRIVER))
            out = folder/f"final-{i:02d}.json"
            with patch.object(keep.shutil,"disk_usage",return_value=SimpleNamespace(free=free)), redirect_stdout(io.StringIO()):
                keep.retain(out, p)
            item = json.loads(out.read_bytes())["retention"]
            assert item["kept"] == root.exists() == accept
            assert item["previous"] == previous and item["bytes"] == size * accept
    print("Retention declines free space at the limit, accepts the exact byte cap and declines one extra byte.")


def boundaries():
    query = dict(one=[[1]], four=[[10000,0,0,0]] + [[0,1,1,1]]*3)
    dots = [[1,100,0,0,0],[0,0,1,1,1]]*32
    result = logic.score(dots,[1]*64,query)["four"]
    assert isclose(result[0],100/sqrt(10009)) and isclose(result[1],3/sqrt(10009))
    refused(lambda:logic.score(dots,[0]+[1]*63,query))
    query["four"] = [[a*b for a in (1,-1,1,-1)] for b in (1,-1,1,-1)]
    refused(lambda:logic.score(dots,[1]*64,query))
    missing = {key:list(range(16)) for key in logic.GROUPS}
    missing.update(pool=list(range(64)),matched=[])
    ids,masks = stream.masks_for(missing)
    assert ids[-1].tolist()==list(range(64)) and torch.equal(masks[0],masks[-1])
    assert direction.cosine(torch.ones(3,3,dtype=torch.float64),True) is None
    assert logic.cosine([[1]*3]*3,1,2,True) is None
    print("Mean of four gradients gives 100 to 3, while mean of cosines gives 1 to 3.")
    print("Zero query mean and candidate norm refused. Empty matched group uses a pool placeholder.")
    # Binary64 cancellation can turn two exact zero vectors into an apparent pass.
    h = Head(torch.full((64,1),1.39),torch.tensor([[-0.4,0.4]]).repeat(64,1))
    e = Embedding(torch.zeros(64,1,dtype=torch.long),torch.zeros(64,1,1),h)
    vectors = h.h.double()*h.residual.double()
    assert torch.equal(vectors[0].expand_as(vectors),vectors)
    g3 = direction.embedding_gram([e],masks[:3])
    g8 = direction.embedding_gram([e],masks)
    a,b,d = 0.6182720057001112, 0.6182720057001114, 0.6182720057001115
    stored = [[a,b,b],[a,d,d],[a,d,d]]
    assert direction.cosine(torch.tensor(stored, dtype=torch.float64),True) == logic.cosine(stored,1,2,True) == 1
    print("Identical vectors with exact centered norm zero. Local rounded Gram replay",
          g3.tolist()==stored and g8[:3,:3].tolist()==stored)
    print("On the recorded rounded Gram both centered cosines are 1. Squared norm", d-b)
