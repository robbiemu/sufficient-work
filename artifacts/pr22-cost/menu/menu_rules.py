"""A full menu of 65 calibration masks on the current projection.

Single in-memory request. No reference table or target ceilings enter the service.
An evaluator supplies the product calls. The offline replay uses the same decision
rules with pinned loss cells in place of raw weights and inputs.
"""
from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if (HERE.parent / "decisions.py").is_file():
    sys.path[:0] = [str(HERE.parent), str(HERE.parent / "rectangle")]

import box
import decisions as d
from service import Service, wire

EXTRA = ("menu-plan.md", "menu_rules.py", "menu_trial.py", "box.py", "norm_split.py",
         "wide_trial.py", "wide_rules.py", "routes.json")
DEN = 64
DIRECT = ("direct", "compact", "separate", "signed")
SCREENS = ("tile", "global", "dispatch", "optimistic", "intervals", "exact_first")
OPTIONS = DIRECT + SCREENS + ("float",)
PRICES = {"optimistic", "exact_first"}


def schedule(pos, r):
    pivot = (pos + (r // 2) * (len(OPTIONS) // 2)) % len(OPTIONS)
    order = OPTIONS[pivot:] + OPTIONS[:pivot]
    return order if r % 2 == 0 else order[::-1]


def at(a, b, j):
    return ((DEN - j)*a + j*b) // DEN


def exact_menu(curve):
    a, b = curve[0][0], curve[-1][0]
    return [d.point(curve, at(a, b, j))[2] for j in range(DEN + 1)]


def endpoints(boxes):
    """Test the local minimizers of (cost, key) and of key separately."""
    first = last = 0
    n = len(boxes)
    for i, pair in enumerate(boxes):
        key = [[(p << n) + (j << i) for p in prices]
               for j, (prices, _) in enumerate(pair)]
        cost = [c for _, c in pair]
        for j in (0, 1):
            if key[j][1] < key[1-j][0]:
                last |= j << i
                break
        else:
            return None
        for j in (0, 1):
            if (cost[j][1], key[j][1]) < (cost[1-j][0], key[1-j][0]):
                first |= j << i
                break
        else:
            return None
    return first, last


def totals(boxes, m):
    a = b = 0
    for _, (lo, hi) in d.select(boxes, m):
        a += lo
        b += hi
    return a, b


def sandwich(cells, mode, poll, meter):
    """Certify answers at both bounding integer ceilings for each position."""
    boxes = box.enclose(cells)
    ends = endpoints(boxes)
    if ends is None:
        return None, "endpoints"
    r, q = ends
    if r == q:
        return [q]*(DEN + 1), "constant"
    if mode == "tile":
        plan, gate = d.mask_plan(cells, meter), d.mask_gate
    elif mode == "global":
        plan, gate = d.global_plan(cells, poll, meter), d.global_gate
    else:
        assert mode == "optimistic"
        plan, gate = d.price_plan(cells, poll, meter), d.price_gate
    if plan is None:
        return None, "plan"
    a, u = totals(boxes, r)
    b, v = totals(boxes, q)
    output, saved = [r], {}
    for j in range(1, DEN):
        low, high = at(a, b, j), at(u, v, j)
        assert 0 <= low <= high
        for budget in (low, high):
            if budget not in saved:
                z = gate(plan, budget)
                if z is None or z is d.WAIT:
                    return None, "bounds"
                saved[budget] = z[0]
        if saved[low] != saved[high]:
            return None, "disagree"
        output.append(saved[low])
    return output + [q], "sandwich"


def differences(boxes, x, y):
    """Sharp extrema of C(x)-C(y), at the two opposite corners for x."""
    low = high = 0
    todo = x ^ y
    while todo:
        bit = todo & -todo
        pair = boxes[bit.bit_length() - 1]
        a, b = pair[bool(x & bit)][1]
        c, h = pair[bool(y & bit)][1]
        low += a - h
        high += b - c
        todo -= bit
    return low, high


def start(left, right):
    """First j at which (DEN-j)*left <= j*right, in an ordered list."""
    assert left >= 0 and right >= 0
    total = left + right
    return (DEN*left + total - 1) // total if total else 0


def switches(boxes, labels, stats, poll):
    """Return all switches or None if the box leaves a position ambiguous."""
    r, q = labels[0], labels[-1]
    thresholds = []
    for i, m in enumerate(labels):
        if i % 256 == 0:
            poll()
        count = (m ^ r).bit_count() + (q ^ m).bit_count()
        if stats["terms"] + count > d.WORK:
            raise box.Limit("relative difference terms")
        pairs = (m != r) + (q != m)
        if stats["pairs"] + pairs > d.WORK:
            raise box.Limit("relative pair visits")
        stats["pairs"] += pairs
        stats["terms"] += count
        stats["relative_terms"] += count
        lo, hi = differences(boxes, m, r) if m != r else (0, 0)
        a, b = differences(boxes, q, m) if m != q else (0, 0)
        early, late = start(lo, b), start(hi, a)
        assert 0 <= early <= late <= DEN
        if early != late:
            return None
        assert not thresholds or thresholds[-1][0] <= early
        thresholds.append((early, m))
    # Several winners can first fit at the same grid point. Use the last.
    assert thresholds[0][0] == 0
    return [d.point(thresholds, j)[1] for j in range(DEN + 1)]


def second_only(cells, labels, poll):
    costs = []
    for i, m in enumerate(labels):
        if i % 256 == 0:
            poll()
        costs.append((sum(item[0][0] for item in d.select(cells, m)), m))
    assert all(x[0] < y[0] for x, y in zip(costs, costs[1:]))
    return [d.point(costs, at(costs[0][0], costs[-1][0], j))[1] for j in range(DEN + 1)]


class Menu(Service):
    """Reuse checked products and caches with a single menu request."""

    def __init__(self, variant, *args):
        assert variant in OPTIONS
        self.variant = variant
        # Set up the common Service machinery with no provisional plan.
        super().__init__("direct", *args)

    def build(self):
        # Service initializes the shared product machinery. Run later so a
        # terminal limit leaves enough information for a partial receipt.
        self.route = ""
        self.stats = {}

    def complete(self, cells):
        table = d.centers(cells)
        if self.variant == "signed":
            table, self.frame = d.transmit(table, self.m, self.k)
        self.solve(table)
        return exact_menu(self.curve)

    def initial(self):
        self.index = 1
        method = self.variant
        if method in DIRECT or method == "float":
            self.route = method
            if method == "separate":
                return self.complete(d.combine(self.products(side="first"),
                                               self.products(side="second")))
            return self.complete(self.products(mode="float" if method == "float" else "exact"))
        if method == "dispatch":
            method = "tile" if self.k > 8192 else "global"
        if method in PRICES:
            self.first = self.products(side="first")
            cells = d.combine(self.first, self.products(mode="bounds", side="second"))
        else:
            cells = self.products(mode="bounds")
        if method in ("intervals", "exact_first"):
            boxes = box.enclose(cells)
            self.stats = stats = Counter()
            try:
                _, rows, _ = box.certify(boxes, work=d.WORK, points=d.MEMORY,
                                         poll=self.tick, order_only=True, stats=stats)
            finally:
                self.meter["expanded"] += stats["extensions"]
            if not stats["conflicts"]:
                labels = [m for _, _, m in rows]
                del rows
                output = switches(boxes, labels, stats, self.tick)
                if output is None:
                    self.route = "second_only"
                    return second_only(self.products(side="second"), labels, self.tick)
                self.route = "switches"
                return output
            self.route = "order"
            del rows, boxes
        else:
            output, self.route = sandwich(cells, method, self.tick, self.meter)
            if output is not None:
                return output
        # Uncertified order, endpoints or interpolation. Keep any exact first side.
        return self.complete(self.products() if self.first is None else
                             d.combine(self.first, self.products(side="second")))

    def encode(self, choices):
        assert len(choices) == DEN + 1
        return b"".join(wire((m, None), self.g) for m in choices)

    def deliver(self):
        return self.encode(self.initial())
