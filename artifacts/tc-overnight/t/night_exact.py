"""Require exact query-factor agreement before reusing any partial score pass."""
from hashlib import sha256
import json
import sys
from time import perf_counter

import night_current as current
import night_keep as keep
from night_data import digest

DRIVER = digest(__file__)
previous = current.query


def fingerprint(q, full):
    """Hash each field in logical row-major order. Never store a query array."""
    state = sha256()
    def add(name,x):
        a=x.detach().numpy()
        state.update(json.dumps([name,str(a.dtype),list(a.shape)],separators=(",",":")).encode()+b"\n")
        if a.flags.c_contiguous:
            state.update(memoryview(a).cast("B"))
        else:
            state.update(a.tobytes(order="C"))
    h=q.emb.readout if full else q
    add("h",h.h)
    add("residual",h.residual)
    if full:
        add("ids",q.emb.ids)
        add("dx",q.emb.dx)
        add("small",q.small)
        for i,blk in enumerate(q.blocks):
            for k,x in vars(blk).items():
                add(str(i)+"."+k,x)
    return state.hexdigest()


def query(book,model,enc,full):
    engine=current.parts.engine
    original=engine.query
    seen=[]
    def checked(*args):
        q,norm,times=original(*args)
        start=perf_counter()
        code=fingerprint(q,full)
        verification=perf_counter()-start
        seen.append(code)
        return q,norm,dict(times,query_source=DRIVER,factor_sha256=code,query_check_s=verification)
    engine.query=checked
    try:
        q,norm,info=previous(book,model,enc,full)
    finally:
        engine.query=original
    pin=info["query"]
    if pin.get("query_source")!=DRIVER or len(pin.get("factor_sha256",""))!=64:
        raise ArithmeticError("query checkpoint lacks an exact factor digest")
    if seen!=([pin["factor_sha256"]] if q is not None else []):
        raise ArithmeticError("resumed query factors changed")
    return q,norm,info


if __name__=="__main__":
    if sys.argv[1]=="final":
        current.parts.complete=keep.retain
    current.query=query
    current.main()
