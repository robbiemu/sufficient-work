"""Record the already-computed scalar summands without changing the reduction."""
from contextlib import contextmanager
from time import perf_counter
import sys

import night_exact
from night_score import Full
from night_data import digest

DRIVER=digest(__file__)
current=night_exact.current
parts=current.parts


@contextmanager
def observer():
    """One guarded worker. A call with identical operands is a squared norm."""
    old=Full.parts
    store=[]
    def capture(g,q):
        value=old(g,q)
        start=perf_counter()
        same=g is q
        rows=value.tolist()
        assert value.shape[1]==29
        store.append((same,rows,perf_counter()-start))
        return value
    Full.parts=capture
    try:
        yield store
    finally:
        Full.parts=old


def query_wrapper(original):
    def measured(model,enc,full):
        if not full:
            return original(model,enc,full)
        with observer() as log:
            q,norm,times=original(model,enc,full)
        (same,rows,cost),=log
        assert same and len(rows)==1
        return q,norm,dict(times,profile_source=DRIVER,components=rows[0],observer_s=cost)
    return measured


def batch_wrapper(original):
    def measured(model,enc,full,q,qnorm,group,folder):
        if not full:
            return original(model,enc,full,q,qnorm,group,folder)
        with observer() as log:
            out=original(model,enc,full,q,qnorm,group,folder)
        (same,norms,s1),(other,dots,s2)=log
        assert same and not other and len(norms)==len(dots)==len(group)==4
        out["sample"].update(profile_source=DRIVER,components=[norms,dots],observer_s=s1+s2)
        return out
    return measured


def main():
    if sys.argv[1]!="final":
        raise ValueError("profile only on final subjects")
    parts.engine.query=query_wrapper(parts.engine.query)
    parts.score_batch=batch_wrapper(parts.score_batch)
    parts.complete=night_exact.keep.retain
    current.query=night_exact.query
    current.main()


if __name__=="__main__":
    main()
