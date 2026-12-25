"""Synthetic stored-feature replays without learned data or ML dependencies."""
from fractions import Fraction as F
from random import Random

from cut_cached import BUILDERS, compare
from four_profile import ALL, FAMILIES, MODES, configuration, setup, restricted, compare_orders, summary
from four_logic import lists
from night_metrics import compare_order


class PrivateTable(dict):
    def __init__(self, permitted, rows):
        super().__init__((i,rows[i]) for i in permitted)


def dataset(seed,opposite):
    rng=Random(seed)
    gram = [[int(i==j) for j in range(4)] for i in range(4)]
    samples=[[0.]+[float(rng.randint(-16,16)) for _ in range(4)] for i in ALL]
    reverse=[[-v for v in r] for r in samples]
    rows=[[4096.,0.,0.] for _ in ALL]
    p = {mode:dict(rows=rows,order=list(ALL),query=dict(norm2=1.)) for mode in MODES}
    p["labels"]=[0]*65
    g = {k:dict(four=gram,one=[[1.]]) for k in MODES}
    dots = dict(head=samples,full=reverse if opposite else samples)
    z=lists(p,dots,g,[0]*4)
    r=compare_order(z["order"]["four_head"],z["order"]["four_full"])
    return p,dict(dots=dots,query_grams=g,choices=z,metrics=dict(four_head=dict(rank=r)))


def check():
    data=configuration(setup())
    pilot=next(iter(data["indices"].values()))[:32]
    rows=[]
    for i in (0,1):
        orig,req=dataset(8402,i)
        # Make undisclosed candidate access an error, and remove all truth labels.
        view={k:dict(rows=PrivateTable(pilot,orig[k]["rows"])) for k in MODES}
        query=dict(dots={k:PrivateTable(pilot,req["dots"][k]) for k in MODES},
                   query_grams=req["query_grams"])
        approval,_,_=restricted(view,query,pilot)
        result=compare_orders(orig,req,pilot)
        for k in FAMILIES:
            assert result["ranking"][k]["pilot"]==approval[k]
            assert approval[k]["approve"]==(not i)
        rows.append(dict(task=str(i),**result))
    y=summary(rows)
    assert all(z["approved"]==1 and z["good"]==1 and z["wrong"]==0 for z in y["families"].values())
    assert y["cutoff"]["maximum_over_all_cells"]<=7
    assert sum(y["center_mismatch"].values())==0
    print("two 64-row pilot-only replays and three separate gates verified")
    test=[(0,0), (1,-1), (-1,1), (1,-2), (-1,2), (1,0), (3,-11), (-3,11)]*8
    stats=compare(test)
    assert stats["switches"]==40 and stats["grid_guarded"]==40*257
    for t in (F(0),F(1,2),F(3,11),F(1),F(1,5)):
        out=sum(1<<i for i,(a,b) in enumerate(test) if (a+b*t)>0)
        for fn in BUILDERS.values():
            assert fn(test)(t)==out
    print("all five cutoff methods agree across all cells of the repeated crossing case")
    orig,req=dataset(777,False)
    req["query_grams"]["head"]["four"]=[[0]*4]*4
    z=restricted(orig,req,pilot)[0]
    assert not any(r["approve"] or r["valid"] for r in z.values())
    print("a zero Gram causes three abstentions")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check()
