"""Replay a measured service using only its logged numerical cells (standard library).

For optimality use check_frontier, which does not call any production solver.
The service is reused here to test correspondence to the timed decisions,
including requests for masked prices, fallback positions and caches.
"""
from bisect import bisect_right
from hashlib import sha256
from types import SimpleNamespace
import json

from service import Service, MASK_ONLY, undo


def pin(data):
    text = json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sha256((text+"\n").encode()).hexdigest()


def answer(curve, b, mask_only=False):
    j = bisect_right(curve, b, key=lambda item:item[0])
    if not j:
        return None
    cost, price, mask = curve[j-1]
    assert cost <= b
    return mask, None if mask_only else price


def row_values(table, side, mask):
    axes = {"first": (0,), "second": (1,), "both": (0,1)}[side]
    return [[[[tile[j if mask is None else mask >> i & 1][axis], 0] for axis in axes]
             for j in (0,1)] for i,tile in enumerate(table)]


class Dimensions:
    """Only shape and logical byte counts, never the original tensors."""
    def __init__(self, m, k):
        self.shape = m, k
        self.nbytes = m*k*4

    def __getitem__(self, s):
        return Dimensions(len(range(*s.indices(self.shape[0]))), self.shape[1])


class Logged(Service):
    def __init__(self, saved, cells, table, m, k, big, paired):
        self.paired = paired
        self.saved, self.cells, self.table = saved, cells, table
        def stub(dim):
            return SimpleNamespace(raw=dim, nbytes=0)
        bank = Dimensions(64,k)
        engine = SimpleNamespace(weights=stub, inputs=stub)
        cache = {} if saved["cache_miss"] else {"x":stub(bank)}
        super().__init__(saved["method"],engine,Dimensions(m,k),bank,cache,"x",lambda:None,big)

    def products(self, mode="exact", side="both", mask=None):
        j = len(self.calls)
        call, comp = self.saved["calls"][j], self.saved["cells"][j]
        assert (call["request"], call["mode"], call["side"], call["mask"]) == (
            self.index, mode, side, mask)
        assert len(call["pieces"]) == len(self.w)
        assert call["ns"] >= sum(p["ns"]["total"] for p in call["pieces"])
        for piece in call["pieces"]:
            assert (piece["mode"],piece["side"]) == (mode,side)
            assert piece["n"] == (64 if side == "both" else 32)
            assert piece["choices"] == (2 if mask is None else 1)
            if self.paired:
                assert self.name in ("bounded_cost","price_first")
                assert piece["physical_n"] == (64 if side=="first" else 0)
                if side == "first":
                    assert j == 0 and mode == "exact" and piece["stage"] == "joint"
                    assert piece["route"] in ("compact","repair","dyadic")
                elif mode == "bounds":
                    assert j==1 and piece["stage"] == "handoff"
                    assert piece["route"] in ("leading","exact_copy")
                else:
                    assert piece["stage"] in ("reuse","finish")
                    assert piece["route"] in ("exact_copy","compact","repair","dyadic")
            else:
                assert "physical_n" not in piece
                assert piece["route"] in (("compact","repair","dyadic") if mode == "exact" else ("fp64",))
            assert piece["fallback"] == (piece["route"] == "dyadic")
        exact = row_values(self.table, side, mask)
        values = exact if mode == "exact" else self.cells[comp["pin"]]
        assert pin(values) == comp["pin"]
        counted = 0
        for x,y in zip(exact,values,strict=True):
            for a,b in zip(x,y,strict=True):
                for (truth,_),(center,err) in zip(a,b,strict=True):
                    counted += 1
                    assert type(err) is int and type(center) is int and min(center,err) >= 0
                    if mode != "float":
                        assert abs(truth-center) <= err
                    if mode != "bounds":
                        assert err == 0
        assert counted == comp["compared"]
        self.calls.append(call)
        return values

    def verify_state(self, name):
        written = self.saved[name]
        for key,value in self.state().items():
            if key not in ("peak_weight_arrays","x_arrays","prepared_weights"):
                assert value == written[key], (key,value,written[key])


def replay(row, cells, ref, m, k, big, ordinary, stress, *, paired=False):
    """Validate one complete arm. Refuse to promote a partial receipt."""
    assert not row.get("unknown") and "stress_cap" not in row
    assert len(row["calls"]) == len(row["cells"]) and m == len(ref["table"])*64
    test = Logged(row,cells,ref["table"],m,k,big,paired)
    mask_only = test.name in MASK_ONLY
    for i, (queries,prefix) in enumerate(((ordinary,""),(stress,"stress_"))):
        raw = [test.ask(b) for b in queries]
        answers = [undo(item,test.g) for item in raw]
        mismatch = [j for j,(b,v) in enumerate(zip(queries,answers,strict=True))
                    if v != answer(ref["curve"],b,mask_only)]
        assert mismatch == row[prefix+"wrong"]
        assert pin(answers) == row[prefix+"replies"]
        if test.name == "float":
            assert pin(answers) == pin(row["uncertified"][i])
        else:
            assert not mismatch
        assert len(test.calls) == (len(row["calls"]) if i else row["ordinary"])
        if i == 0:
            assert sum(map(len,raw)) == row["reply_bytes"]
        test.verify_state("post_stress" if i else "state")
    if test.frame is not None:
        assert sha256(test.frame).hexdigest() == ref["packet"]
    log = row["clocks"]
    for key in ("prefix","prefix_poll","prefix_serialize"):
        assert len(log[key]) == len(ordinary) and sorted(log[key]) == log[key]
    assert log["setup"] <= log["prefix"][0]
    assert log["poll"] == log["prefix_poll"][-1]
    for cost, guard, encode in zip(log["prefix"],log["prefix_poll"],log["prefix_serialize"],strict=True):
        assert cost >= guard + encode >= 0
    assert log["stress"] >= log["stress_poll"] >= 0
    for start, end in ((0,row["ordinary"]),(row["ordinary"],len(row["calls"]))):
        assert sum(q["ns"] for q in row["calls"][start:end]) <= (
            log["prefix"][-1] if start == 0 else log["stress"])
    return sum(check["compared"] for check in row["cells"])
