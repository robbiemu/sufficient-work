"""Read only pinned tables and proofs. Run from the project root on Python 3.11."""
from bisect import bisect_right
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

base = Path("artifacts/tc-overnight")
shared = base / "shared"
saved = shared / "fused"
policies = ("separate", "fused")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def display(x):
    return f"{Decimal(x.numerator)/x.denominator:.15f}"


for line in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
    expected, name = line.split("  ", 1)
    assert digest(Path(name)) == expected, name

stack = load(saved / "stack.json")
report = load(base / "reports/fusion.json")
for filename, sha in stack["pins"].items():
    folder = base / "checks" if filename == "night_guard.py" else shared
    assert digest(folder / filename) == sha
banks = stack["banks"]
meta = stack["meta"]
unit = Q(2) ** meta["unit"]
assert unit == Q(1, 2**160) and meta == report["meta"]
assert len(banks) == len(report["local"]) == 96


def bank_checks():
    # Each input has two batches of 32 columns. Both codes and scales are charged.
    grouped = [("qkv", 896, [896, 128, 128]), ("o", 896, [896]),
               ("gate_up", 896, [4864, 4864]), ("down", 4864, [896])]
    layers = [0, 12, *range(1, 12), *range(13, 24)]
    seen = weights = separate = fused = pairs = 0
    identical = higher = lost = 0
    for idx, (bank, local) in enumerate(zip(banks, report["local"], strict=True)):
        stem, width, outputs = grouped[idx % 4]
        assert local["bank"] == bank["bank"] == f"b{layers[idx//4]:02d}_{stem}"
        assert local["positions"] == bank["ids"] == list(range(seen, seen + len(outputs)))
        seen += len(outputs)
        assert local["candidates"] == bank["count"]
        pairs += sum(bank["count"].values())
        weights += sum(outputs) * (width // 2 + 2)
        act = 64 * (width + 2)
        assert act == bank["activation"]
        separate += len(outputs)*act
        fused += act
        s, f = (bank["curves"][policy] for policy in policies)
        assert local["points"] == [len(s), len(f)]
        for row in (s, f):
            assert row and all(x < y and a > b for (x, a, _), (y, b, _) in pairwise(row))
            for x, a, actions in row:
                assert type(x) is type(a) is int and min(x, a) >= 0
                for m, (arm, mask) in zip(outputs, actions, strict=True):
                    assert arm in ("00", "01", "10", "11") and 0 <= mask < 1 << (m//64)
        assert all(len({arm for arm, _ in actions}) == 1 for _, _, actions in f)
        assert s[0][0] <= f[0][0]
        miss = worse = same = 0
        for t in sorted({x for x, _, _ in s + f}):
            i, j = (bisect_right([x for x, _, _ in row], t)-1 for row in (s, f))
            assert i >= 0
            if j < 0:
                miss += 1
            else:
                assert f[j][1] >= s[i][1]
                worse += f[j][1] > s[i][1]
                same += f[j][1] == s[i][1]
        assert [miss, worse, same] == [local[k] for k in ("lost_feasibility", "worse", "same")]
        assert local["identical"] == (miss + worse == 0)
        if len(outputs) > 1:
            identical += miss + worse == 0
            lost += miss > 0
            higher += worse > 0
        else:
            assert not miss + worse
    assert report["tally"] == dict(identical=identical, higher=higher, lost=lost, alternatives=pairs)
    assert seen == 168 and weights == meta["weight_bytes"]
    assert separate == meta["separate_xbytes"] and fused == meta["fused_xbytes"]
    print("banks", len(banks), "projections", seen, "local counts", identical, lost, higher)
    print("W4 bytes", weights, "A8 bytes", separate, fused, "totals", weights+separate,
          weights+fused, "saved", separate-fused)


def check_stop(policy, rows):
    # Use logged widths only. Never expand a product of frontiers.
    answer = stack["answers"][policy]
    stats = report[policy]
    entries = answer["work"]
    order = sorted(range(len(rows)), key=lambda i: (len(rows[i]), i))
    used = peak = 0
    size = 1
    assert not answer["done"] and len(entries["stages"]) == stats["completed"] == 90
    for j, (index, previous, n, next_size) in enumerate(entries["stages"]):
        assert index == order[j] and previous == size and n == len(rows[index])
        assert 1 <= next_size <= size*n
        used += size*n
        peak = max(peak, size + 2*size*n)
        size = next_size
    index = order[90]
    count = size*len(rows[index])
    assert entries["stop"] == stats["stop"] == [index, count, size+2*count]
    assert used == entries["used"] == stats["expanded"] <= 50_000_000
    assert peak == entries["peak"] == stats["peak"] <= 1_000_000 < size+2*count
    return used


def check_hull(policy, rows):
    answer = stack["answers"][policy]
    stats = report[policy]
    h = []
    encoded = sha256()
    for x, y, code in answer["expected"]:
        encoded.update(f"{x} {y} {code}\n".encode("ascii"))
        packed = int(code, 16)
        # Low bits correspond to the first bank in capture order.
        xb = ya = 0
        for row in rows:
            packed, j = divmod(packed, 1 << (len(row)-1).bit_length())
            b, a, _ = row[j]
            xb += b
            ya += a
        assert packed == 0 and (xb, ya) == (x, y)
        h.append((x, y))
    assert encoded.hexdigest() == answer["mixed_sha256"]
    assert len(h) == stats["vertices"] == 222
    assert h[0][0] == sum(r[0][0] for r in rows)
    assert h[-1][1] == sum(r[-1][1] for r in rows)
    assert Q(stats["lower_second"]) == unit*h[0][0]
    assert Q(stats["lower_first"]) == unit*h[-1][1]
    supports = [(h[-1][1], 0, 1)]
    ratios, drops = [], []
    for (x, a), (y, b) in pairwise(h):
        p, q = a-b, y-x
        assert p > 0 and q > 0
        if len(supports) > 1:
            _, prev_p, prev_q = supports[-1]
            assert prev_p*q > p*prev_q
        c = sum(min(p*u + q*v for u, v, _ in row) for row in rows)
        assert c == p*x + q*a == p*y + q*b
        supports.append((c, p, q))
        ratios.append(Q(p, b))
        drops.append(p*unit)
    assert max(drops) == Q(stats["max_drop"]) and max(ratios) == Q(stats["relative"])
    print(policy, "vertices", len(h), "checked edges", len(supports)-1,
          "first feasible budget", display(h[0][0]*unit), "tail starts", display(h[-1][0]*unit))
    print("prefix absolute and percent suprema of brackets", display(max(drops)),
          display(100*max(ratios)))
    return h, supports


def bracket(data, t):
    h, supports = data
    assert t >= h[0][0]
    # Dual envelope, independent of which edge is active.
    low = max(Q(c-p*t, q) for c, p, q in supports)
    high = h[bisect_right([x for x, a in h], t)-1][1]
    assert 0 < low <= high
    return low, high


def check_tree(policy, rows, hull, target, prior):
    packet = load(saved / f"point-{policy}.json")
    reserve = saved / f"point-{policy}.reserve"
    that = load(reserve)
    result = packet["result"]
    view = report[policy]["midpoint"]
    assert policy == packet["policy"] == view["policy"]
    assert packet["reserve"] == digest(reserve)
    assert packet["stack"] == digest(saved / "stack.json") == that["stack"]
    assert that["measure"] == digest(shared / "measure_point_checked.py")
    assert that["solver"] == digest(shared / "stack_point.py")
    assert Q(packet["budget"]) == target and Q(view["second_budget"]) == target*unit
    assert result["status"] == view["status"] == "optimal"
    assert all(packet[k] == v >= 0 for k, v in view["times"].items())
    assert packet["peak_kib"] == view["peak"]
    selected = []
    for j, row in zip(result["witness"], rows, strict=True):
        assert type(j) is int and 0 <= j < len(row)
        selected.append(row[j])
    spent = sum(b for b, _, _ in selected)
    cost = sum(a for _, a, _ in selected)
    assert spent == result["second"] <= target and cost == result["first"]
    assert Q(view["first"]) == cost*unit
    assert Q(view["second"]) == Q(view["interval_start"]) == spent*unit
    lower, upper = bracket(hull, target)
    assert lower < cost < upper and Q(report[policy]["expected_middle"]) == unit*lower

    # Half-open ranges and recursive descent parse a full binary prefix code.
    # This particular pair of logs uses exclusively price leaves.
    stream = iter(result["proof"])
    seen = set()
    limits = []
    peak = nodes = leaves = zero = visits = 0

    def visit(ranges, waiting):
        nonlocal peak, nodes, leaves, zero, visits
        peak = max(peak, waiting+1)
        nodes += 1
        label, p, q = next(stream)
        assert type(p) is type(q) is int
        seen.update(enumerate(ranges))
        if label == "split":
            assert 0 <= p < len(rows)
            start, end = ranges[p]
            cut = q+1
            assert start < cut < end
            def part(left, right):
                return ranges[:p] + [(left, right)] + ranges[p+1:]
            visit(part(start, cut), waiting+1)
            visit(part(cut, end), waiting)
            return
        assert label == "price" and p >= 0 and q > 0
        leaves += 1
        # Work with residuals from the selected witness, in exact integer ticks.
        margin = q
        for row, (start, end), (b0, a0, _) in zip(rows, ranges, selected, strict=True):
            margin += min(q*(a-a0) + p*(b-b0) for b, a, _ in row[start:end])
            visits += end-start
        assert margin > p*(target-spent)
        if p:
            limits.append(spent + Q(margin, p))
        else:
            zero += 1

    visit([(0, len(row)) for row in rows], 0)
    assert next(stream, None) is None
    end = min(limits)
    assert spent <= target < end
    assert packet["check"] == dict(floors=0, prices=leaves, read=visits,
                                   strict_upper=str(end), lower=spent)
    assert Q(view["interval_end_exclusive"]) == end*unit
    counts = result["counter"]
    assert counts == view["work"]
    assert nodes == 2*leaves-1 == view["boxes"] == counts["opened"] <= that["boxes"] == 12001
    assert leaves == view["leaves"] and peak == result["peak_pending"]
    assert nodes+peak <= 65_536
    assert counts["local"] == sum(h-l for _, (l, h) in seen)
    k, n = len(rows), sum(map(len, rows))
    assert counts["local"] <= nodes*n
    assert all(0 <= counts[j] <= nodes*(n-k) for j in ("ordered", "finishing"))
    build = counts["local"] + counts["ordered"] + counts["finishing"] + k*(2*nodes+2)
    verify = visits+k
    reserve = (4*n+2*k)*that["boxes"]+k
    assert build+verify == view["inspected_bound"] <= 4*n*nodes+3*k <= reserve
    assert reserve == result["reserved"] <= that["charges"] == 40_000_000
    assert prior+that["charges"] <= 50_000_000
    print(policy, "nodes", nodes, "leaves", leaves, "zero prices", zero,
          "peak waiting incl. current", peak, "leaf reads", visits)
    print("charges build verify sum prior reserve", build, verify, build+verify, prior, reserve)
    print("lower optimum prefix", *(display(x*unit) for x in (lower, cost, upper)))
    print("certified [start, end)", display(spent*unit), display(end*unit))
    return spent*unit, end*unit, cost*unit


def compare(hulls):
    s, f = hulls
    assert s[0][0][0] < f[0][0][0]
    starts = sorted({x for h, _ in hulls for x, _ in h if x >= f[0][0][0]})
    bands = report["bounds"]
    assert bands["events"] == len(starts) == 368
    sr = [bracket(s, x) for x in starts]
    fr = [bracket(f, x) for x in starts]
    lows, highs = [], []
    for i, (start, cell) in enumerate(zip(starts, bands["cells"], strict=True)):
        j = min(i+1, len(starts)-1)
        low = (fr[j][0]-sr[i][1])*unit
        high = (fr[i][1]-sr[j][0])*unit
        assert 0 < low <= high
        assert cell == dict(start=str(start*unit), low=str(low), high=str(high))
        lows.append(low)
        highs.append(high)
    assert min(lows) == Q(bands["low"]) == lows[-1] == highs[-1]
    assert max(highs) == Q(bands["high"]) == highs[0] > max(highs[1:])
    assert sr[0][0] > sr[1][0]  # strict at every t in the first half-open cell
    print("cells incl. constant tail", len(starts))
    print("uniform gap [lower, upper)", min(lows), max(highs))
    print("decimal", display(min(lows)), display(max(highs)))


bank_checks()
tables = [[b["curves"][p] for b in banks] for p in policies]
hulls = [check_hull(p, t) for p, t in zip(policies, tables, strict=True)]
separate = hulls[0][0]
target = Q(separate[0][0] + separate[-1][0], 2)
print("midpoint budget", display(target*unit))
s, f = [check_tree(p, t, h, target, check_stop(p, t))
        for p, t, h in zip(policies, tables, hulls, strict=True)]
assert Q(report["difference"]) == f[2]-s[2] > 0
print("midpoint gap", f[2]-s[2], display(f[2]-s[2]), "percent", display(100*(f[2]-s[2])/s[2]))
print("joint [start, end)", max(s[0], f[0]), min(s[1], f[1]))
compare(hulls)
print("OK")
