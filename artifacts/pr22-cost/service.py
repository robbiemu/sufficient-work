"""One complete calibration service with private caches for one map.

Measurement of an arm starts before construction. Cache hits emit the very
same bytes. Read-only post-run comparisons and clocks are in study.py.
"""
from collections import Counter
from time import perf_counter_ns as now

import decisions as d


METHODS = ("direct", "signed", "cost_first", "price_first", "bounded_cost",
           "bounded_price", "decision", "global", "float", "global_price", "limited")
GLOBAL = {"global", "global_price"}
MASK_ONLY = {"decision", "global", "float"}


def wire(reply, g):
    if reply is None:
        return b"\x00"
    mask, price = reply
    assert 0 <= mask < 1 << g
    field = mask.to_bytes((g+7)//8, "little")
    if price is None:
        return b"\x01" + field
    return b"\x02" + field + price.to_bytes(max(1, (price.bit_length()+7)//8), "little")


def undo(data, g):
    if data == b"\x00":
        return None
    size = (g+7)//8
    mask = int.from_bytes(data[1:1+size], "little")
    assert data[0] in (1, 2) and (len(data) == size+1) == (data[0] == 1)
    return mask, None if data[0] == 1 else int.from_bytes(data[1+size:], "little")


class Service:
    def __init__(self, name, engine, weight, inputs, cache, group, tick, big=False):
        assert name in METHODS
        self.name, self.engine, self.tick = name, engine, tick
        self.ns, self.calls, self.meter = Counter(), [], Counter()
        self.m, self.k = weight.shape
        self.g = self.m//64
        self.miss = group not in cache
        if self.miss:
            cache[group] = engine.inputs(inputs)
        self.x = cache[group]
        chunk = (max(1, min(32, 8500000 // (64*self.k))) * 64 if big else self.m)
        self.w = [engine.weights(weight[i:i+chunk]) for i in range(0, self.m, chunk)]
        self.memo, self.exact_prices = {}, {}
        self.curve = self.plan = self.frame = self.clipped = None
        self.take = self.first = self.second = self.ceiling = None
        self.fallback = self.capped = None
        self.index = self.hits = self.peak_w = 0
        # The study retains the returned small tables for an after-the-fact
        # audit. No method may read another method's data during a request.
        self.archive = []
        self.build()

    def products(self, mode="exact", side="both", mask=None):
        start = now()
        rows, diagnostics = [], []
        for chunk in self.w:
            self.tick()
            bits = len(chunk.raw)//64
            local = None if mask is None else ((mask >> len(rows)) % (1 << bits))
            saved, detail = self.engine.run(chunk, self.x, mode, side, local)
            assert len(saved) == bits
            rows.extend(saved)
            diagnostics.append(detail)
        assert len(rows) == self.g
        self.peak_w = max(self.peak_w, sum(c.nbytes for c in self.w))
        self.archive.append((mode, side, mask, rows))
        self.calls.append(dict(request=self.index, mode=mode, side=side, mask=mask,
                               ns=now()-start, pieces=diagnostics))
        return rows

    def solve(self, table):
        t = now()
        self.curve = d.checked(d.exact_curve(table, self.tick, meter=self.meter), table)
        self.ns["solve_verify"] += now()-t
        self.plan = self.first = self.second = None
        self.w = []

    def full(self, rows):
        table = d.centers(rows)
        if self.name == "signed":
            t = now()
            table, self.frame = d.transmit(table, self.m, self.k)
            self.ns["encode_copy_decode"] += now()-t
        self.solve(table)

    def build(self):
        if self.name in {"direct", "signed"}:
            self.full(self.products())
        elif self.name == "limited":
            self.clipped = d.centers(self.products())
            self.w = []
        elif self.name == "float":
            self.full(self.products(mode="float"))
        elif self.name == "cost_first":
            self.second = self.products(side="second")
            self.ceiling = sum(min(a[0][0], b[0][0]) for a,b in self.second)
        elif self.name == "price_first":
            self.first = self.products(side="first")
            self.take = sum((a[0][0] > b[0][0]) << i for i,(a,b) in enumerate(self.first))
            self.best = sum(a[0][0] for a in d.select(self.first, self.take))
            self.second = self.products(side="second", mask=self.take)
            self.ceiling = sum(a[0][0] for a,b in self.second)
        elif self.name == "bounded_cost":
            self.first = self.products(side="first")
            costs = self.products(mode="bounds", side="second")
            t = now()
            self.plan = d.price_plan(d.combine(self.first, costs), self.tick, self.meter)
            self.ns["solve_verify"] += now()-t
        else:
            estimates = self.products(mode="bounds")
            t = now()
            self.plan = (d.global_plan(estimates, self.tick, self.meter) if self.name in GLOBAL
                         else d.mask_plan(estimates, self.meter))
            if self.plan is None:
                self.capped = 1
            self.ns["solve_verify"] += now()-t

    def finish(self):
        self.fallback = self.index
        self.plan = None  # Release the provisional frontier before exact search.
        if self.first is None:
            self.full(self.products())
        else:
            self.full(d.combine(self.first, self.products(side="second")))

    def answer(self, budget):
        if self.clipped is not None:
            # Limit the initial search. Reuse all smaller answers and only
            # buy the complete frontier when a higher ceiling actually arrives.
            if self.ceiling is None:
                t = now()
                self.ceiling = budget
                curve = d.exact_curve(self.clipped, self.tick, ceiling=budget, meter=self.meter)
                if curve:
                    d.checked(curve, self.clipped)
                else:
                    assert sum(min(a[1], b[1]) for a,b in self.clipped) > budget
                self.curve = curve
                self.ns["solve_verify"] += now()-t
            elif budget > self.ceiling:
                self.curve = None
                self.solve(self.clipped)
                self.clipped = None
        if self.curve is not None:
            return d.exact_reply(self.curve, budget)
        if self.name == "cost_first":
            if self.ceiling > budget:
                return None
            self.full(d.combine(self.products(side="first"), self.second))
        elif self.name == "price_first":
            if self.ceiling <= budget:
                return self.take, self.best
            other = self.products(side="second", mask=((1 << self.g)-1)^self.take)
            # A single-mask call duplicates its cost in both option slots.
            both = [(b[0], a[1]) if self.take >> i & 1 else (a[0], b[1])
                    for i, (a,b) in enumerate(zip(self.second, other, strict=True))]
            self.full(d.combine(self.first, both))
        else:
            t = now()
            fn = (d.price_gate if self.name == "bounded_cost" else
                  d.global_gate if self.name in GLOBAL else d.mask_gate)
            reply = fn(self.plan, budget)
            self.ns["gate"] += now()-t
            if reply is d.WAIT:
                self.finish()
            elif self.name not in {"bounded_price","global_price"} or reply is None:
                return reply
            else:
                mask, _ = reply
                if mask not in self.exact_prices:
                    rows = self.products(side="first", mask=mask)
                    self.exact_prices[mask] = sum(a[0][0] for a,b in rows)
                return mask, self.exact_prices[mask]
        return d.exact_reply(self.curve, budget)

    def ask(self, budget):
        self.index += 1
        if budget in self.memo:
            self.hits += 1
        else:
            reply = self.answer(budget)
            t = now()
            if reply is not None and self.name in MASK_ONLY:
                reply = reply[0], None
            self.memo[budget] = wire(reply, self.g)
            self.ns["serialize"] += now()-t
        return self.memo[budget]

    def state(self):
        """Array payload and serialized reply bytes, separate from container sizes."""
        return dict(expanded=self.meter["expanded"], peak_weight_arrays=self.peak_w, x_arrays=self.x.nbytes,
                    source_bf16_weights=2*self.m*self.k if self.w else 0,
                    source_bf16_inputs=2*64*self.k if self.w else 0,
                    borrowed_x=self.x.raw.nbytes,
                    borrowed_w=sum(c.raw.nbytes for c in self.w),
                    prepared_weights=sum(c.nbytes for c in self.w),
                    packet_bytes=len(self.frame or b""),
                    memo_bytes=sum(map(len, self.memo.values())), cache_hits=self.hits,
                    plan_size=(len(self.plan[3]) if self.name in GLOBAL and self.plan is not None
                               else len(self.plan or ())), knots=len(self.curve or ()),
                    prices=len(self.exact_prices), fallback=self.fallback, cap=self.capped)
