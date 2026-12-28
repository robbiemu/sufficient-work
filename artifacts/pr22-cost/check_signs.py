"""Verify both bit conventions against the original tile cells and every knot."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path

import decisions as d
from inputs import HERE, read
from check_frontier import check
from replay import MODELS, path


def exchange(table,m,k):
    """Require both encodings to implement the same two affine functions."""
    assert len(table)*64==m
    reconstructed,wire = d.transmit(table,m,k)
    a,b,origin,delta = d.loss_sketch.unpack(wire)
    assert (a,b)==(m,k)
    # A one in storage selects /8. A one in the paper's S selects /7.
    base7,base8 = ([sum(t[h][j] for t in table) for j in (0,1)] for h in (0,1))
    paper = [u[j]-v[j] for u,v in table for j in (0,1)]
    assert delta==[-v for v in paper]
    assert origin==base7 and d.evaluate(reconstructed,0)==tuple(base7)
    assert base8==[origin[j]+sum(delta[j::2]) for j in (0,1)]
    # These two identities check every mask by additivity.
    assert [v[j]-u[j] for u,v in reconstructed for j in (0,1)]==delta
    assert base7==[base8[j]+sum(paper[j::2]) for j in (0,1)]
    return wire,origin,delta,base8,paper


def verify(gold,m,k,counts):
    table = gold["table"]
    wire,origin,delta,base8,paper = exchange(table,m,k)
    assert sha256(wire).hexdigest()==gold["packet"]
    full = (1<<len(table))-1
    assert check(table,gold["curve"])["ok"]
    # The independent verifier favors the smaller bit string. After
    # switching both columns this checks the opposite physical tie rule.
    # On these archived tables the smallest and largest optimizers coincide.
    inverted = [(b,a,full^mask) for b,a,mask in gold["curve"]]
    assert check([pair[::-1] for pair in table],inverted)["ok"]
    counts["packets"] += 1
    for v in delta:
        counts["positive" if v>0 else "negative" if v<0 else "zero"] += 1
    for b,a,mask in gold["curve"]:
        assert d.evaluate(table,mask)==(a,b)
        assert d.loss_sketch.evaluate(origin,delta,mask)==(a,b)
        s = full^mask
        assert d.loss_sketch.evaluate(base8,paper,s)==(a,b)
        counts["knots"] += 1


def tie():
    # One nonzero W row (8,1), one X2 column 127 e2, X1 zero.
    cost = (127*73)**2 << 514
    t = [[(0,cost),(0,0)]]
    _,origin,delta,base8,paper = exchange(t,64,2)
    assert delta==[0,-cost] and paper==[0,cost]
    assert origin==[0,cost] and base8==[0,0]
    for b in (cost-1,cost):
        feasible = [(a,-s) for s in (0,1)
                    for a,v in [d.loss_sketch.evaluate(base8,paper,s)] if v<=b]
        value,neg_s = min(feasible)
        assert d.exact_reply(d.exact_curve(t),b)==(1+neg_s,value)==(int(b<cost),0)
    # Using smallest S instead at the tie changes the selected recipe.
    assert min(-v for _,v in feasible)==0 and -neg_s==1
    swapped = [t[0][::-1]]
    assert check(swapped,[(0,0,0)])["ok"]
    assert not check(swapped,[(0,0,0),(cost,0,1)])["ok"]


def verify_all(root):
    tie()
    counts = Counter()
    for model,(depth,_,layout) in MODELS.items():
        for pop in ("prior","refresh"):
            for i in range(depth):
                ref = read(path(root,"oracle",model,i,pop))[0]
                assert set(layout)==set(ref["maps"])
                for name,(_,_,m,k) in layout.items():
                    verify(ref["maps"][name],m,k,counts)
    assert counts["packets"]==824
    print("Both mask conventions and the price tie verified",dict(counts))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=HERE/"receipts")
    verify_all(p.parse_args().root)
