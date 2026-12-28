"""Add the clocks from the paired trials. Use replay.py first for correctness.

All comparisons use a whole method for a whole group of projections in each
rotation. Alternatives may change with rotation and prefix. No minimum over
individual maps or retries. All times below are integer nanoseconds.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
import argparse
import json

from cohort import PAIRS, budgets
from inputs import HERE, capture, read
from replay import MODELS, layout, path
from service import METHODS, MASK_ONLY
from prefix import account

DIRECT = ("direct", "signed", "price_first", "cost_first", "limited")
PRICED = tuple(a for a in METHODS if a not in MASK_ONLY)
MASK = tuple(a for a in METHODS if a != "float")
SCREENS = ("bounded_cost", "bounded_price", "global_price", "decision", "global")
HIGHLIGHTS = (1, 2, 4, 8, 16, 32, 64)
CONDITIONS = ("infeasible", "interior", "unconstrained")


def contract(method):
    return MASK if method in MASK_ONLY else PRICED


def condition(curve, b):
    if b < curve[0][0]:
        return "infeasible"
    if b >= curve[-1][0]:
        return "unconstrained"
    return "interior"


def float_errors(row, gold, ordinary):
    """Reprice each distinct wrong floating mask at the exact original cells."""
    from bisect import bisect_right
    curve, table = gold["curve"], gold["table"]
    boundary = [b+i for b,_,_ in curve for i in (-1,0,1)]
    actual = {}
    results = []
    for trial in row["passes"]:
        entry, = (r for r in trial if r["method"]=="float")
        errors = Counter()
        for budgets, replies, kind, key in zip((ordinary,boundary),entry["uncertified"],
                ("ordinary","stress"),("wrong","stress_wrong"),strict=True):
            wrong = []
            for j,(b,v) in enumerate(zip(budgets,replies,strict=True)):
                i = bisect_right(curve,b,key=lambda item:item[0])
                mask = None if v is None else v[0]
                if mask == (curve[i-1][2] if i else None):
                    continue
                wrong.append(j)
                if mask is None:
                    label = "refused"
                else:
                    assert v[1] is None and 0 <= mask < 1 << len(table)
                    if mask not in actual:
                        actual[mask] = tuple(sum(t[(mask>>bit)&1][k]
                                             for bit,t in enumerate(table)) for k in (0,1))
                    price, cost = actual[mask]
                    if cost > b:
                        label = "over"
                    else:
                        assert i and (price,mask)>tuple(curve[i-1][1:])
                        label = "dearer" if price>curve[i-1][1] else "tie"
                errors[kind,label] += 1
            assert wrong == entry[key]
        results.append(errors)
    return results


def series():
    return [0] * 64


def add(total, values):
    for i, v in enumerate(values):
        total[i] += v


@dataclass
class Rotation:
    # Total observed charges and two increasingly generous discounts
    # for the comparator only. All three exclude common acquisition.
    raw: list = field(default_factory=series)
    # Conservative extra preparation charge for an aggregate candidate.
    carry: list = field(default_factory=series)
    free: list = field(default_factory=series)
    relaxed: list = field(default_factory=series)
    accounted: Counter = field(default_factory=Counter)
    high: Counter = field(default_factory=Counter)
    falls: Counter = field(default_factory=Counter)
    routes: Counter = field(default_factory=Counter)
    products: Counter = field(default_factory=Counter)
    stages: Counter = field(default_factory=Counter)

    def charge(self, a, row, kind):
        assert not a.get("unknown") and "stress_cap" not in a
        c, state = a["clocks"], a["state"]
        assert len(c["prefix"]) == 64
        add(self.raw, c["prefix"])
        # Give an alternative its delivery encoding and all internal poll calls
        # for free. Overlap only makes the second discount more conservative.
        discounted = [x-p-e for x,p,e in zip(c["prefix"], c["prefix_poll"],
                                                c["prefix_serialize"], strict=True)]
        assert min(discounted) >= 0
        add(self.free, discounted)
        # Also waive all reported solver and verification time, even any yet
        # to be incurred in this sequence. This is a bound, not a timed route.
        extra = sum(c["stages"].get(k, 0) for k in ("gate", "solve_verify", "encode_copy_decode"))
        if a["method"] in ("direct", "signed"):
            # Waive all setup outside the eager product call too. This
            # includes in-setup cleanup as well as ordinary allocations.
            product = sum(z["ns"] for z in a["calls"] if z["request"]==0)
            remaining = c["setup"] - product - extra
            assert remaining >= 0
            extra += remaining
        add(self.relaxed, [max(0, t-extra) for t in discounted])
        self.stages.update(c["stages"])
        t = self.accounted
        t.update(maps=1, setup=c["setup"], poll=c["poll"], stress=c["stress"],
                 stress_poll=c["stress_poll"], release=a["release_ns"], audit=a["audit_ns"],
                 ordinary_wrong=len(a["wrong"]), stress_wrong=len(a["stress_wrong"]),
                 reply_bytes=a["reply_bytes"], cap=int(bool(state["cap"])))
        for k in ("expanded", "packet_bytes", "cache_hits", "prepared_weights", "memo_bytes",
                  "borrowed_w", "source_bf16_weights", "knots", "prices", "plan_size",
                  "python_index"):
            t[k] += state[k]
        for k in ("peak_weight_arrays", "prepared_weights", "python_index", "x_arrays", "expanded"):
            self.high[k] = max(self.high[k], state[k])
        stop = state["fallback"]
        self.falls[stop or 0] += 1
        if stop:
            assert 1 <= stop <= 64 and a["post_stress"]["fallback"] == stop
            t["fall_" + kind[stop-1]] += 1
        elif a["post_stress"]["fallback"]:
            assert 64 < a["post_stress"]["fallback"] <= 64 + row["stress_count"]
            t["new_stress_fallback"] += 1
        for j, call in enumerate(a["calls"]):
            if j >= a["ordinary"]:
                t["stress_products"] += call["ns"]
                continue
            t["product_calls"] += 1
            t["product_ns"] += call["ns"]
            if call["request"]:
                t["deferred"] += call["ns"]
            if stop and call["request"] == stop:
                t["fallback_products"] += call["ns"]
            for piece in call["pieces"]:
                self.routes[piece["route"]] += 1
                t["reused_digit_grids"] += int(piece.get("reused_target", False))
                self.products.update(piece["ns"])
        assert t["product_ns"] <= self.raw[-1]


def rotations():
    return {m: [Rotation() for _ in range(4)] for m in METHODS}


@dataclass
class Group:
    counts: Counter = field(default_factory=Counter)
    arms: dict = field(default_factory=rotations)

    def charge(self, row, gold, asks):
        curve = gold["curve"]
        assert curve and gold["cap"] is None and not row.get("oracle_cap")
        kind = [condition(curve, b) for b in asks]
        stress = [condition(curve, b+e) for b, _, _ in curve for e in (-1,0,1)]
        assert len(stress) == row["stress_count"]
        self.counts.update(maps=1, choices=2*len(gold["table"]), knots=len(curve),
                           weights=row["load"]["bytes"], read_weight=row["load"]["ns"],
                           packet=gold["packet_bytes"], first_distinct=len(set(asks)),
                           interior_maps=int("interior" in kind))
        self.counts["first_" + kind[0]] += 1
        self.counts.update("ordinary_" + k for k in kind)
        self.counts.update("stress_" + k for k in stress)
        assert len(row["passes"]) == 4
        for r, trial in enumerate(row["passes"]):
            assert sorted(t["method"] for t in trial) == sorted(METHODS)
            for a in trial:
                self.arms[a["method"]][r].charge(a, row, kind)

    def best(self, methods, r, count, rate="raw"):
        return min((getattr(self.arms[m][r], rate)[count-1], m) for m in methods)

    def gaps(self, method, count, tier="free", pool=None):
        assert method in MASK and 1 <= count <= 64
        peers = tuple(k for k in (pool or contract(method)) if k != method)
        # A priced answer can also serve a mask. Supply MASK explicitly
        # when evaluating the priced method for that weaker output.
        assert peers and (pool==MASK or set(peers).issubset(contract(method)))
        return [self.best(peers, r, count, tier)[0] - arm.raw[count-1] - arm.carry[count-1]
                for r, arm in enumerate(self.arms[method])]

    def wins(self, method, tier="free", pool=None):
        return [i for i in range(1,65) if min(self.gaps(method,i,tier,pool)) > 0]


class Panel:
    def __init__(self, root, model, split, stage):
        self.model, self.split, self.stage = model, split, stage
        self.total, self.layers, self.families = Group(), {}, defaultdict(Group)
        self.common, self.starts = Counter(), {}
        self.carry = []
        self.float_errors = [Counter() for _ in range(4)]
        act_read = set()
        keep = {(method,r):set() for method in METHODS for r in range(4)}
        for i, offset, groups in layout(model, stage):
            timing = read(path(root,"trial",model,i,split))[0]
            truth = read(path(root,"oracle",model,i,split))[0]
            prev = read(path(root,"previous",model,i))[0]
            assert timing["layer"] == i and timing["model"] == model and timing["cohort"] == split
            self.layers[i] = block = Group()
            for name in ("input_ns","audit_setup_ns","common_poll_ns","journal_write_ns",
                         "journal_read_ns","elapsed_ns","resumed"):
                self.common[name] += timing[name]
            self.common["peak_kib"] = max(self.common["peak_kib"], timing["peak_kib"])
            started = timing["started_unix_ns"]
            if started in self.starts:
                assert self.starts[started] == timing["startup_ns"]
            self.starts[started] = timing["startup_ns"]
            for pos, (name,(_,bank,m,k)) in enumerate(groups.items(), offset):
                row = timing["rows"][name]
                assert row["pos"] == pos
                if (i,bank) not in act_read:
                    act_read.add((i,bank))
                    self.common["bf16_input_bytes"] += 2*k*64
                gold = truth["maps"][name]
                asks = budgets(prev["maps"][name]["floor"])
                errors = float_errors(row,gold,asks)
                for saved,more in zip(self.float_errors,errors,strict=True):
                    saved.update(more)
                for group in (self.total, block, self.families[name]):
                    group.charge(row, gold, asks)
                for r, trial in enumerate(row["passes"]):
                    for entry in trial:
                        key = entry["method"], r
                        st = entry["state"]
                        if st["source_bf16_inputs"] and (i,bank) not in keep[key]:
                            keep[key].add((i,bank))
                            target = self.total.arms[key[0]][r].accounted
                            target["source_bf16_inputs"] += st["source_bf16_inputs"]
                            target["borrowed_x_needed"] += st["borrowed_x"]
            charges, events = account(timing["rows"], groups)
            self.carry.extend(dict(layer=i, **row) for row in events)
            for (key,r), vec in charges.items():
                add(self.total.arms[key][r].carry, vec)
                add(block.arms[key][r].carry, vec)
            for r, sizes in enumerate(timing["x_cache"]):
                for key, size in sizes.items():
                    hp = self.total.arms[key][r].high
                    hp["layer_x_cache"] = max(hp["layer_x_cache"],size)
        self.common["startup_ns"] = sum(self.starts.values())
        self.common["weight_ns"] = self.total.counts["read_weight"]
        self.resident = self.common["weight_ns"] + self.common["input_ns"]
        self.shared = self.resident + self.common["startup_ns"] + self.common["common_poll_ns"]
        for m, arms in self.total.arms.items():
            for arm in arms:
                assert arm.accounted["maps"] == self.total.counts["maps"]
                if m != "float":
                    assert not arm.accounted["ordinary_wrong"] and not arm.accounted["stress_wrong"]

    def raw_totals(self, method, count):
        return [self.resident + a.raw[count-1] for a in self.total.arms[method]]

    def outside(self, wrapper):
        # Upper charge for unattributed time. Subtract only disjoint recorded
        # spans and the shared items we charge explicitly. Keep retries.
        omitted = sum(a.raw[-1] + a.accounted["stress"] + a.accounted["audit"]
                      for arms in self.total.arms.values() for a in arms)
        upper = wrapper - omitted - self.shared
        assert upper >= 0
        return upper



def runs(values):
    """Inclusive runs of strictly positive comparisons. Preserve reversals."""
    spans = []
    for x in values:
        if spans and spans[-1][1] + 1 == x:
            spans[-1][1] = x
        else:
            spans.append([x,x])
    return ",".join(str(a) if a==b else f"{a}-{b}" for a,b in spans) or "none"


def as_dict(panel, detail=False):
    out = dict(model=panel.model, split=panel.split, stage=panel.stage,
               common=dict(panel.common), resident=panel.resident,
               counts=dict(panel.total.counts), starts=panel.starts, shared_prep=panel.carry)
    for key, group in [("all",panel.total),
                       *((f"layer{i}",g) for i,g in panel.layers.items()),
                       *panel.families.items()]:
        if key != "all" and not detail:
            continue
        # Convert Counters to dictionaries directly. dataclasses.asdict
        # reconstructs Counter by counting (key,value) pairs.
        rows = {m:[{k:(dict(v) if isinstance(v,Counter) else v)
                    for k,v in vars(a).items()} for a in xs] for m,xs in group.arms.items()}
        out[key] = dict(counts=dict(group.counts), methods=rows)
    return out


def describe(panel, methods=METHODS):
    group = panel.total
    print(panel.model,panel.split,panel.stage,group.counts["maps"],"maps",group.counts["knots"],
          "knots",panel.common["resumed"],"restored arms")
    print("  ceiling classes (below minimum / interior / unconstrained)")
    for label in ("first","ordinary","stress"):
        print(" ",label,*(group.counts[label+"_"+x] for x in CONDITIONS))
    print("  resident seconds in each rotation. Wins require all four.")
    for m in methods:
        fmt = lambda count: " ".join(f"{ns/1e9:.6f}" for ns in panel.raw_totals(m,count))
        peers = [runs(group.wins(m,t)) for t in ("raw","free","relaxed")] if m in MASK else ["uncertified"]
        print(f"  {m:14} {fmt(1)}  |  {fmt(64)}  |  {' / '.join(peers)}")
        if m in SCREENS:
            arr = group.arms[m]
            print("   vs direct family free/relaxed",
                  *(runs(group.wins(m,t,DIRECT)) for t in ("free","relaxed")),
                  "ordinary no fallback",*(a.falls[0] for a in arr),
                  "new stress fallback",*(a.accounted["new_stress_fallback"] for a in arr))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=HERE/"receipts")
    p.add_argument("--model",choices=MODELS,nargs="+",default=list(MODELS))
    p.add_argument("--split",choices=PAIRS,nargs="+",default=list(PAIRS))
    p.add_argument("--stage",choices=["dev","hold"],nargs="+",default=["dev","hold"])
    p.add_argument("--methods",choices=METHODS,nargs="+",default=METHODS)
    p.add_argument("--jsonl",choices=("summary","detail"),
                   help="exact values for every prefix or additionally every layer and map family")
    args = p.parse_args()
    for model in args.model:
        for split in args.split:
            for stage in args.stage:
                panel = Panel(args.root, model, split, stage)
                if args.jsonl:
                    print(json.dumps(as_dict(panel,args.jsonl=="detail"),separators=(",",":")))
                else:
                    describe(panel,args.methods)
