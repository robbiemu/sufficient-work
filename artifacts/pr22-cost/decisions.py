"""Exact lexicographic budget search and two conservative decision certificates.

A row has two options, each a pair of (center, radius) integer loss cells.
All units are 2^-532. None means proven infeasible. WAIT requests exact work.
"""
from bisect import bisect_right
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if (HERE.parent / "tc-overnight").is_dir():
    sys.path.insert(0, str(HERE.parent / "tc-overnight/shared"))
import frontier
import loss_sketch

WAIT = object()
LIMIT = 4096
WORK = 50_000_000
MEMORY = 1_000_000


def select(obj, mask):
    return (row[mask >> i & 1] for i, row in enumerate(obj))


def combine(first, second):
    assert len(first) == len(second)
    return [[(a[0], b[0]) for a, b in zip(x, y, strict=True)]
            for x, y in zip(first, second, strict=True)]


def centers(rows):
    return [[(a, b) for (a, _), (b, _) in tile] for tile in rows]


def transmit(exact, m, k):
    """An actual in-memory handoff followed by reconstruction without source access."""
    z, v = loss_sketch.grouped_coefficients(exact, 1)
    packet = loss_sketch.pack(m, k, z, v)
    delivered = memoryview(packet).tobytes()
    h, w, rest, delta = loss_sketch.unpack(delivered)
    assert (h, w) == (m, k)
    # Shift to nonnegative rows with the same pair of sums for every mask.
    out = []
    for a, b in zip(delta[::2], delta[1::2], strict=True):
        x, y = max(0, -a), max(0, -b)
        rest[0] -= x
        rest[1] -= y
        out.append([(x, y), (x+a, y+b)])
    assert min(rest) >= 0 and out
    out[0] = [(x+rest[0], y+rest[1]) for x, y in out[0]]
    return out, delivered


def exact_curve(table, tick=lambda: None, ceiling=None, meter=None):
    """Loss two as cost, packed first loss then mask as the value to minimize."""
    g = len(table)
    ranked = [[(a << g, b), ((c << g) + (1 << i), d)]
              for i, ((a, b), (c, d)) in enumerate(table)]
    base, moves = frontier.reduce_choices(ranked)
    if ceiling is not None and base[0] > ceiling:
        return []
    remaining = WORK - (meter["expanded"] if meter is not None else 0)
    if ceiling is None:
        result, usage = frontier.deterministic(base, moves, MEMORY, remaining, tick)
        expanded = usage["expanded"]
    else:
        result = [base]
        expanded = 0
        for c, gain, i in sorted(moves, key=frontier.rate, reverse=True):
            tick()
            if base[0] + c > ceiling:
                continue
            if 3*len(result) > MEMORY or expanded + 2*len(result) > remaining:
                raise frontier.ResourceLimit(dict(next_group=i, before=len(result),
                    expanded=expanded, worst_resident=3*len(result)))
            expanded += 2*len(result)
            result = frontier.transition(result, c, gain, 1 << i)
            del result[bisect_right(result, ceiling, key=lambda p:p[0]):]
    if meter is not None:
        meter["expanded"] += expanded
    assert frontier.staircase(result)
    # Reuse the frontier slots. A second full copy can cross the live cap.
    for i, (b, p, mask) in enumerate(result):
        result[i] = b, p >> g, mask
    return result


def point(curve, budget):
    pos = bisect_right(curve, budget, key=lambda p:p[0])-1
    if pos < 0:
        return None
    return curve[pos]


def exact_reply(curve, budget):
    item = point(curve, budget)
    if item is None:
        return None
    _, price, mask = item
    return mask, price


def evaluate(table, mask):
    assert 0 <= mask < 1 << len(table)
    a = b = 0
    for first, second in select(table, mask):
        a += first
        b += second
    return a, b


def checked(curve, table):
    """Check each stored witness once, including price and cost, before caching."""
    assert curve and curve[0][0] == sum(min(x[1], y[1]) for x, y in table)
    for b, price, mask in curve:
        assert (price, b) == evaluate(table, mask)
    return curve


def price_plan(rows, tick=lambda: None, meter=None):
    lower = []
    upper = []
    for row in rows:
        lower.append([])
        upper.append([])
        for (a, e), (b, f) in row:
            assert e == 0
            lower[-1].append((a, max(0, b-f)))
            upper[-1].append(b+f)
    curve = checked(exact_curve(lower, tick, meter=meter), lower)
    for i, (b, price, mask) in enumerate(curve):
        curve[i] = b, price, mask, sum(select(upper, mask))
    return curve


def price_gate(plan, budget):
    best = point(plan, budget)
    if best is None:
        return None
    _, price, mask, high = best
    return (mask, price) if high <= budget else WAIT


def bounds(a, e):
    return max(0, a-e), a+e


def mask_plan(rows, meter=None):
    """Retain every possibly winning bit unless its local replacement is proved."""
    n = len(rows)
    fixed = [0]*5
    free = []
    for i, row in enumerate(rows):
        options = []
        for j, (first, second) in enumerate(row):
            a, z = bounds(*first)
            b, y = bounds(*second)
            bit = j << i
            options.append((b, (a << n) + bit, y, (z << n) + bit, bit))
        left, right = options
        if left[2] <= right[0] and left[3] < right[1]:
            win = left
        elif right[2] <= left[0] and right[3] < left[1]:
            win = right
        else:
            free.append(options)
            continue
        for k, v in enumerate(win):
            fixed[k] += v
    if 1 << len(free) > LIMIT:
        return None
    if meter is not None:
        meter["expanded"] += 2*((1 << len(free))-1)
        if meter["expanded"] > WORK:
            raise frontier.ResourceLimit()
    # Coalesce nothing by optimistic dominance. Even an option with worse
    # lower endpoints can beat an uncertain winner at its upper endpoints.
    items = [tuple(fixed)]
    for options in free:
        items = [(b+s, a+p, y+t, z+q, mask+bit)
                 for b, a, y, z, mask in items for s, p, t, q, bit in options]
    return items


def mask_gate(plan, budget):
    if plan is None:
        return WAIT
    win = rival = None
    for b, a, y, z, mask in plan:
        if b > budget:
            continue
        if win is None or a < win[0]:
            rival = None if win is None else win[0]
            win = (a, y, z, mask)
        elif rival is None or a < rival:
            rival = a
    if win is None:
        return None
    _, y, z, mask = win
    if y <= budget and (rival is None or z < rival):
        return mask, None
    return WAIT


def global_plan(rows, tick=lambda: None, meter=None):
    """Give the floating control a uniform certificate and two best keys per prefix."""
    g = len(rows)
    ea = eb = 0
    states = [(0, 0)]
    expanded = 0
    for i, row in enumerate(rows):
        tick()
        ea += max(o[0][1] for o in row)
        eb += max(o[1][1] for o in row)
        if expanded + 2*len(states) > WORK or 5*len(states) > MEMORY:
            return None
        expanded += 2*len(states)
        if meter is not None:
            meter["expanded"] += 2*len(states)
            if meter["expanded"] > WORK:
                raise frontier.ResourceLimit()
        pairs = sorted((b + v, a + (u << g) + (j << i)) for b, a in states
                       for j, ((u, _), (v, _)) in enumerate(row))
        # Two preferred prefixes with no greater cost exclude this one from
        # both first and second place, for every common completion.
        states = []
        best = rival = None
        for cost, score in pairs:
            if best is None or score < best:
                best, rival = score, best
            elif rival is None or score < rival:
                rival = score
            else:
                continue
            states.append((cost, score))
    return g, ea, eb, states


def global_gate(plan, budget):
    if plan is None:
        return WAIT
    g, ea, eb, states = plan
    best = rival = None
    for b, score in states:
        if b > budget+eb:
            break
        if best is None or score < best:
            rival, best = best, score
            cost = b
        elif rival is None or score < rival:
            rival = score
    if best is None:
        return None
    if cost+eb <= budget and (rival is None or best+(2*ea << g) < rival):
        return best % (1 << g), None
    return WAIT
