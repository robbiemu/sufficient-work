"""Recover preparation used by a short prefix but timed on a later request.

A layer is visited one projection at a time. Caches are private to each
method and rotation, and shared only on a common activation bank. Clocks
cover W and X together. Charge a whole recorded stage at most once per
prefix when part of its X work would otherwise be missing. This bounds a
component of the recorded bill. It is not a new measurement.
"""
from collections import defaultdict
from dataclasses import dataclass


@dataclass(frozen=True)
class Charge:
    bank: str
    producer: str
    call: int
    stage: str
    request: int
    ns: int


def physical(key, call):
    if key in ("fused","endpoint"):
        # Both halves use digits on the first logical call. A later
        # completion may recompute products, but does no X preparation.
        cols = {part["physical_n"] for part in call["pieces"]}
        if cols == {0}:
            return ()
        assert cols == {64} and call["mode"]=="exact" and call["side"]=="first"
        return ((0,"split"), (1,"split"))
    sides = {"both": (0,1), "first": (0,), "second": (1,)}
    kind = "split" if call["mode"]=="exact" else "widen"
    return [(half,kind) for half in sides[call["side"]]]


def account(rows, layout):
    # The execution order is supplied by the architecture, not by the
    # alphabetical row order of the JSON file.
    origins = {}
    starts = {}
    consumers = defaultdict(set)
    residual = {}
    for name, (_,bank,_,_) in layout.items():
        for rotation, trial in enumerate(rows[name]["passes"]):
            for arm in trial:
                key = arm.get("variant",arm["method"])
                tag = (key,rotation)
                for j,c in enumerate(arm["calls"][:arm["ordinary"]]):
                    # Prefix 1 includes setup (index zero).
                    t = max(1,c["request"])
                    assert t <= 64
                    for half,mode in physical(key,c):
                        for stage in ("code",mode):
                            cell = tag,bank,half,stage
                            if cell not in origins:
                                # The first weight chunk prepares the bank.
                                clocks = c["pieces"][0]["ns"]
                                cost = clocks[stage]
                                rest = clocks["total"] - sum(v for k,v in clocks.items() if k!="total")
                                assert cost >= 0 and rest >= 0
                                residual[tag,name,j] = rest
                                origins[cell] = Charge(bank,name,j,stage,t,cost)
                            event = tag,origins[cell]
                            if t < origins[cell].request:
                                starts[event] = min(t,starts.get(event,64))
                                consumers[event].add(name)
    # Include the entire unallocated part of a producer's first chunk
    # clock once. This also covers slice setup and conversions' call overhead.
    for (tag,q),start in list(starts.items()):
        rest = residual[tag,q.producer,q.call]
        overhead = Charge(q.bank,q.producer,q.call,"overhead",q.request,rest)
        event = (tag,overhead)
        starts[event] = min(starts.get(event,64),start)
        consumers[event].update(consumers[tag,q])
    extra = defaultdict(lambda:[0]*64)
    evidence = []
    for (tag,q),start in starts.items():
        for prefix in range(start,q.request):
            extra[tag][prefix-1] += q.ns
        evidence.append(dict(method=tag[0],rotation=tag[1],bank=q.bank,
                             producer=q.producer,consumers=sorted(consumers[tag,q]),
                             first=start,last=q.request-1,call=q.call,stage=q.stage,
                             charge_ns=q.ns))
    assert all(not v[-1] for v in extra.values())
    return dict(extra),evidence
