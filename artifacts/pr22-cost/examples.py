"""Two actual 7B development cases. Read the archived cells, then check the decisions."""
import argparse
from decimal import Decimal, localcontext
from pathlib import Path

from decisions import WAIT, global_plan, global_gate, mask_plan
from inputs import HERE, read
from replay import path, budgets


def load(root, layer, name):
    def item(tag, population=None):
        return read(path(root,tag,"qwen7",layer,population))[0]

    previous = item("previous")["maps"][name]
    ref = item("oracle","refresh")["maps"][name]
    row = item("trial","refresh")["rows"][name]
    assert len(row["passes"])==4
    return budgets(previous["floor"]), ref, row


def arm(trial, name):
    result, = (a for a in trial if a["method"]==name)
    return result


def near_equality(root):
    asks, ref, row = load(root,0,"v_proj")
    floor = asks[1]
    # Enumerate the eight-bit mask directly.
    table = ref["table"]
    assert len(table)==8
    loss = lambda m,j: sum(pair[(m>>i)&1][j] for i,pair in enumerate(table))
    assert floor == min(loss(m,1) for m in range(256))
    assert min((loss(m,0),m) for m in range(256) if loss(m,1)<=floor)==(floor,168)
    errors = set()
    for trial in row["passes"]:
        raw = arm(trial,"float")
        a = row["bounded"][raw["cells"][0]["pin"]]
        f = sum(min(left[1][0],right[1][0]) for left,right in a)
        assert all(z==0 for pair in a for opt in pair for value,z in opt)
        assert f>floor and raw["wrong"]==list(range(1,64,8))
        assert all(raw["uncertified"][0][i] is None for i in raw["wrong"])
        errors.add(f-floor)
        for method in ("bounded_cost","bounded_price","global_price","decision","global"):
            checked = arm(trial,method)
            assert checked["state"]["fallback"]==2 and not checked["wrong"]
    delta, = errors
    with localcontext() as ctx:
        ctx.prec = 24
        print("Layer 0, value projection, mask 168 at the previous floor",
              Decimal(floor)/2**532,"float excess",Decimal(delta)/2**532)


def undecided(rows):
    def dominates(a,b,i):
        (price,ep),(cost,ec) = a
        (other,eq),(right,er) = b
        # The first argument's tie preference is the zero option.
        return cost+ec <= max(0,right-er) and (price+ep,i)<(max(0,other-eq),1-i)
    return sum(not (dominates(a,b,0) or dominates(b,a,1)) for a,b in rows)


def wide_case(root, name):
    asks, ref, row = load(root,14,name)
    sizes = set()
    for trial in row["passes"]:
        local = arm(trial,"decision")
        common = arm(trial,"global")
        pin = local["cells"][0]["pin"]
        assert pin==common["cells"][0]["pin"]
        cells = row["bounded"][pin]
        n = undecided(cells)
        assert len(cells)==296 and n>12 and mask_plan(cells) is None
        assert local["state"]["cap"] and local["state"]["fallback"]==1
        assert common["state"]["fallback"] is None
        assert common["post_stress"]["fallback"]==len(asks)+1==65
        plan = global_plan(cells)
        feasible = 0
        for b in asks:
            reply = global_gate(plan,b)
            options = [(p,m) for c,p,m in ref["curve"] if c<=b]
            feasible += bool(options)
            assert reply is not WAIT and reply==((min(options)[1],None) if options else None)
        assert feasible==40
        sizes.add((n,len(plan[3])))
    (free,states), = sizes
    assert (free,states)=={"gate_proj":(17,110),"up_proj":(20,276)}[name]
    print("Layer 14,",name,"of 296 bits left free",free,"global states",states,
          "40 feasible, 24 infeasible, first global fallback at request 65")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=HERE/"receipts")
    root = p.parse_args().root
    near_equality(root)
    for family in ("gate_proj","up_proj"):
        wide_case(root,family)
