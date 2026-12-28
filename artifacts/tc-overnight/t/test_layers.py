"""Cross-check scalar logging on noncontiguous, tied inputs with nonzero blocks."""
import torch
from tempfile import TemporaryDirectory
from pathlib import Path
from unittest.mock import patch

import night_layers as layers
import night_score
from night_score import Block, Embedding, Full, Head
from night_panel import query
from night_chunks import score_batch


def make(n):
    h=Head(torch.randn(n,3),torch.randn(n,11))
    e=Embedding(torch.randint(0,11,(n,4)),torch.randn(n,4,3),h)
    cols=[3,5,3,3,3,3,10,5]
    return Full(e,torch.randn(n,8),[Block(*(torch.randn(n,d,4).transpose(1,2)
                                          for d in cols)) for _ in range(24)])


def test(folder):
    torch.manual_seed(29)
    g,q=make(4),make(1)
    def ask(model,enc,full):
        f={1:q,4:g}[len(enc)]
        return (f if full else f.emb.readout),dict(count=len(enc))
    eng=layers.parts.engine
    with patch.object(eng,"evaluate",ask),patch.object(eng,"poll"):
        enc=list(range(5))
        for full in (False,True):
            x,n,t=layers.query_wrapper(query)(None,enc,full)
            assert ("components" in t)==full
            if full:
                assert t["components"]==q.parts(q).tolist()[0]
            y=layers.batch_wrapper(score_batch)(None,enc,full,x,n,list(range(4)),folder)
            assert ("components" in y["sample"])==full
            feature=g if full else g.emb.readout
            raw=night_score.scores(feature,x,n)
            assert y["rows"]==torch.stack(raw,1).tolist()
            if full:
                norm,dot=y["sample"]["components"]
                assert norm==g.parts(g).tolist() and dot==g.parts(q).tolist()
                assert [r[0] for r in dot]==g.emb.readout.dot(q.emb.readout).tolist()
                assert y["folded"]==night_score.scores(g.emb.readout,q.emb.readout,
                                      q.emb.readout.dot(q.emb.readout))[2].tolist()
    saved=Full.parts
    try:
        with layers.observer():
            raise SystemExit(75)
    except SystemExit:
        assert Full.parts is saved
    print("29 components, singleton and batch, both scores unchanged, observer restored")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    with TemporaryDirectory() as tmp:
        test(Path(tmp).resolve())
