"""Adversarial restart tests for the in-process query digest."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import io
import contextlib

import torch
import night_exact as guard
from night_score import Block, Embedding, Full, Head

c=guard.current


def example(full,sign):
    h=Head(torch.tensor([[1.]]),torch.tensor([[-0.5,0.5]]))
    if not full:
        h.h*=sign
        return h
    z=torch.zeros(1,1,1)
    emb=Embedding(torch.zeros(1,1,dtype=torch.long),z,h)
    return Full(emb,torch.tensor([[2.*sign]]),[Block(*(z.clone() for _ in range(8)))])


def check(root,full):
    p=c.parts
    mode="full" if full else "head"
    good,bad=example(full,1),example(full,-1)
    norm=good.dot(good)
    assert norm.item()==bad.dot(bad).item()
    assert guard.fingerprint(good,full)!=guard.fingerprint(bad,full)
    original_hash=guard.fingerprint(good,full)
    targets=[good.emb.ids,good.emb.dx,good.small,good.emb.readout.residual,
             good.emb.readout.h,*vars(good.blocks[0]).values()] if full else [good.h,good.residual]
    for x in targets:
        x+=1
        assert guard.fingerprint(good,full)!=original_hash
        x-=1
        assert guard.fingerprint(good,full)==original_hash
    def call(x):
        return (x,norm,dict(norm2=norm.item(),count=1))
    with (patch.object(p,"FOLDER",root),patch.object(p.engine,"source",return_value={"v":"toy"}),
          patch.object(p.engine,"query",return_value=call(good)) as inner,patch.object(p,"poll"),
          contextlib.redirect_stdout(io.StringIO())):
        def restart():
            return c.Current(["unit"],mode)
        book=restart()
        _,_,initial=guard.query(book,None,None,full)
        assert inner.call_count==1 and not book.repeats
        for pos in range(17):
            if pos<16:
                inner.return_value=call(bad)
                try:
                    guard.query(restart(),None,None,full)
                except ArithmeticError as exc:
                    assert "factors changed" in str(exc)
                else:
                    raise AssertionError("equal-norm change went undetected")
                inner.return_value=call(good)
            trial=restart()
            q,norm1,actual=guard.query(trial,None,None,full)
            assert actual==initial and p.engine.query is inner
            if pos<16:
                assert q is good and norm1 is norm
                trial.piece(f"{mode}-{pos:02d}",lambda _:dict(checked=pos))
            else:
                assert q is norm1 is None and inner.call_count==33
    print(mode,len(targets),"factor fields checked, 16 changed repeats rejected, 16 valid repeats accepted")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    with TemporaryDirectory() as d:
        check(Path(d).resolve(),False)
        check(Path(d).resolve(),True)
