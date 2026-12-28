"""Independent packing and primal checks on the two saved W4A8 summaries."""

from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise, product
from pathlib import Path
import gzip
import json
import subprocess
import sys

HERE = Path(__file__).resolve().parent
FOLLOW = HERE.parents[1]
TARGET = FOLLOW / "fixed-menu"
FRONTIER = FOLLOW / "frontier"
STACK = FOLLOW.parent / "tc-overnight/shared/fused/stack.json"
UNIT = 1 << 160
ALLOWANCES = ("0", "0.01", "0.1", "1", "10")
sys.path.insert(0, str(TARGET))
import query as submitted_query

submitted = submitted_query.check


def archived(name, stack):
    raw = gzip.decompress((FRONTIER / "tables" / (name + ".txt.gz")).read_bytes())
    receipt = json.loads((FRONTIER / "receipts" / (name + ".json")).read_bytes())["result"]
    assert sha256(raw).hexdigest() == receipt["curve_sha256"]
    rows = [(int(x), int(y), int(t, 16)) for x, y, t in (line.split() for line in raw.splitlines())]
    assert len(rows) == receipt["points"] and F(receipt["unit"]) == F(1, UNIT)
    assert all(x < u and y > v for (x, y, _), (u, v, _) in pairwise(rows))
    xs = [p[0] for p in rows]
    vertices = []
    for x, y, tag in stack["answers"][name]["expected"]:
        i = bisect_left(xs, x)
        assert rows[i] == (x, y, int(tag, 16))
        vertices.append(i)
    assert vertices[0] == 0 and vertices[-1] == len(rows) - 1
    edges = []
    for i, j in pairwise(vertices):
        x, y, _ = rows[i]
        u, v, _ = rows[j]
        edges.append(F(v - y, u - x))
        assert all((b - y) * (u - x) >= (v - y) * (a - x) for a, b, _ in rows[i:j])
    assert all(m < n < 0 for m, n in pairwise(edges))
    return rows, vertices


def reverse_hard(points, err):
    """Hit disjoint bands of acceptable row indices from the largest budget down."""
    ids = []
    last = len(points) - 1
    while last >= 0:
        first = last
        while first and points[first - 1][1] <= points[last][1] + err:
            first -= 1
        ids.append(first)
        last = first - 1
    return sorted(ids)


def price_packing(points, vertices, err, candidates):
    """Test prices directly and obtain right limits by inspecting known vertices."""
    width = max(1, points[-1][0] - points[0][0])
    reference = [points[i] for i in vertices]
    used = set()
    chosen = []
    p, q = 0, 1
    while True:
        bound = min(x * p + y * q for x, y in reference) + err * q
        far_n, far_d = 0, 1
        best = None
        infinite = False
        for i in candidates:
            x, y = points[i]
            if x * p + y * q > bound:
                continue
            assert i not in used
            used.add(i)
            if i == 0:
                best, infinite = 0, True
            if infinite:
                continue
            hi_n, hi_d = reference[0][1] + err - y, x - reference[0][0]
            for u, v in reference:
                if u >= x:
                    break
                n, d = v + err - y, x - u
                if n * hi_d < hi_n * d:
                    hi_n, hi_d = n, d
            assert hi_n * q >= p * hi_d
            if best is None or hi_n * far_d > far_n * hi_d:
                best, far_n, far_d = i, hi_n, hi_d
        assert best is not None
        chosen.append(best)
        if infinite:
            return sorted(chosen)
        # Every finite entry or exit price has reduced denominator at most width.
        p, q = 2 * width * far_n + 1, 2 * width * far_d


def value(points, xs, x):
    i = bisect_right(xs, x) - 1
    assert i >= 0
    u, v = points[i]
    if i == len(points) - 1 or x == u:
        return v
    a, b = points[i + 1]
    return v + F((b - v) * (x - u), a - u)


def primal(points, vertices, ids, err, hard):
    assert ids[0] == 0 and sorted(set(ids)) == ids
    if hard:
        for j, (_, y) in enumerate(points):
            i = ids[bisect_right(ids, j) - 1]
            assert points[i][1] <= y + err
        return
    full = [points[i] for i in vertices]
    menu = [points[i] for i in ids]
    fx = [x for x, _ in full]
    mx = [x for x, _ in menu]
    for x in sorted(set(fx + mx)):
        assert value(menu, mx, x) <= value(full, fx, x) + err


def direct_interval(points, reference, i, err):
    """Intersect all half-lines, keeping exact unreduced integer bounds."""
    x, y = points[i]
    low_n, low_d = 0, 1
    high_n, high_d = 0, 0
    for u, v in reference:
        if u > x:
            n, d = y - err - v, u - x
            if n * low_d > low_n * d:
                low_n, low_d = n, d
        elif u < x:
            n, d = v + err - y, x - u
            if not high_d or n * high_d < high_n * d:
                high_n, high_d = n, d
        elif y > v + err:
            return None
    if high_d and high_n * low_d < low_n * high_d:
        return None
    return F(low_n, low_d), F(high_n, high_d) if high_d else None


def check_marks(points, reference, candidates, marks, err):
    marked = bytearray(len(points))
    for price in marks:
        p, q = price.as_integer_ratio()
        bound = min(x * p + y * q for x, y in reference) + err * q
        hits = 0
        for i in candidates:
            x, y = points[i]
            if x * p + y * q <= bound:
                assert marked[i] == 0
                marked[i] = 1
                hits += 1
        assert hits


def query_checks(name, kind, ids, rows, vertices, stack):
    hard = kind == "hard"
    mx = [rows[i][0] for i in ids]

    def law(x):
        if x < mx[0]:
            return []
        j = bisect_right(mx, x) - 1
        if hard or j + 1 == len(ids) or x == mx[j]:
            return [(j, F(1))]
        den = mx[j + 1] - mx[j]
        return [(j, (mx[j + 1] - x) / den), (j + 1, (x - mx[j]) / den)]

    probes = [F(mx[0]) - F(1, 2), F(rows[-1][0]) + 1]
    probes += list(map(F, mx)) + [F(x + y, 2) for x, y in pairwise(mx)]
    for x in probes:
        assert submitted_query.serve(rows, ids, hard, x / UNIT) == law(x)

    budget = 102700
    command = [sys.executable, "-B", str(TARGET / "query.py"), name, "1", kind, str(budget)]
    answer = json.loads(subprocess.check_output(command))
    cli_calls = 1
    assert answer["status"] == "feasible" and answer["entries"] == len(ids)
    assert answer["address_bits"] == (len(ids) - 1).bit_length()
    assert F(answer["minimum_second"]) == F(rows[0][0], UNIT)
    assert (answer["stack"], answer["rule"], F(answer["allowance"]), F(answer["budget"])) == (name, kind, 1, budget)
    expected_law = law(F(budget * UNIT))
    assert [(o["index"], F(o["mass"])) for o in answer["options"]] == expected_law
    totals = [F(0), F(0)]
    for option, (address, prob) in zip(answer["options"], expected_law, strict=True):
        i = ids[address]
        x, y, tag = rows[i]
        assert option["row"] == i
        costs = [0, 0]
        actions = []
        for bank in stack["banks"]:
            arms = bank["curves"][name]
            tag, digit = divmod(tag, 1 << (len(arms) - 1).bit_length())
            b, a, fields = arms[digit]
            costs[0] += b
            costs[1] += a
            actions.extend([r, arm, hex(mask)] for r, (arm, mask) in zip(bank["ids"], fields, strict=True))
        assert tag == 0 and costs == [x, y]
        assert actions == option["actions"] and [row[0] for row in actions] == list(range(168))
        totals[0] += prob * x / UNIT
        totals[1] += prob * y / UNIT
    assert totals == [F(answer["second"]), F(answer["first"])] and totals[0] <= budget
    optimum_ids = range(len(rows)) if hard else vertices
    full = [(rows[i][0], rows[i][1]) for i in optimum_ids]
    fx = [x for x, _ in full]
    reference = full[bisect_right(fx, budget * UNIT) - 1][1] if hard else value(full, fx, budget * UNIT)
    assert reference / F(UNIT) <= totals[1] <= reference / F(UNIT) + 1
    if kind == "mean":
        for x, expected in ((F(mx[0]) - F(1, 2), []), (F(mx[0]), [(0, F(1))]),
                            (F(rows[-1][0]) + 1, [(len(ids) - 1, F(1))])):
            edge = json.loads(subprocess.check_output([*command[:-1], str(x / UNIT)]))
            cli_calls += 1
            assert edge["status"] == ("feasible" if expected else "infeasible")
            assert [(o["index"], F(o["mass"])) for o in edge.get("options", [])] == expected
            if expected:
                i = ids[expected[0][0]]
                assert (F(edge["second"]), F(edge["first"])) == (F(rows[i][0], UNIT), F(rows[i][1], UNIT))
    return len(probes), len(answer["options"]), cli_calls


def small_checks():
    cases = 0
    for n in range(1, 6):
        for ys in combinations(range(7), n):
            points = list(zip((0, 1, 3, 4, 8), reversed(ys)))
            rows = [(x, y, i) for i, (x, y) in enumerate(points)]
            vertices = submitted.hull(rows)
            for err in (0, 1, 2, 7):
                for i in range(n):
                    reference = direct_interval(points, points, i, err)
                    assert submitted.interval(rows, vertices, i, err) == reference
                for pool in (range(n), vertices):
                    chosen = price_packing(points, vertices, err, pool)
                    primal(points, vertices, chosen, err, False)
                    source, marks = submitted.cover(rows, err, pool is vertices)
                    assert len(chosen) == len(source)
                    for i in pool:
                        hits = sum(points[i][1] + p * points[i][0] <=
                                   min(y + p * x for x, y in points) + err for p in marks)
                        assert hits <= 1
                cases += 1
    points = [(0, 8), (1, 3), (2, 2), (3, 0)]
    vertices = [0, 1, 3]
    assert direct_interval(points, points, 2, 0) is None
    assert price_packing(points, vertices, 2, range(4)) == [0, 2]
    assert price_packing(points, vertices, 2, vertices) == vertices
    print("short staircase cases", cases, "unsupported example 2 3")


def reducing():
    w = [F(2, 5), F(2, 5), F(4, 13), F(6, 25)]
    a = [F(3, 4), F(3, 4), F(1), F(1, 4)]
    b = [F(1, 2), F(1, 2), F(1, 4), F(1)]
    assignments = {(sum(bit * v * z for bit, v, z in zip(bits, b, w)),
                    sum((1 - bit) * u * z for bit, u, z in zip(bits, a, w)))
                   for bits in product((0, 1), repeat=4)}
    edge_prices = sorted({u / v for u, v in zip(a, b)})
    tests = [edge_prices[0] / 2, *(F(left + right, 2) for left, right in pairwise(edge_prices)), edge_prices[-1] + 1]
    exposed = set()
    contacts = set()
    for price in tests + edge_prices:
        low = min(y + price * x for x, y in assignments)
        hit = {(x, y) for x, y in assignments if y + price * x == low}
        contacts.update(hit)
        if price in tests:
            assert len(hit) == 1
            exposed.update(hit)
    assert len(exposed) == 4 and contacts - exposed == {(F(18, 65), F(9, 25))}
    print("four reducing planes", len(edge_prices), "prices", len(exposed), "vertices", len(contacts), "contacts")


def main():
    assert __debug__
    digest = sha256((TARGET / "SHA256SUMS").read_bytes()).hexdigest()
    assert digest == "ceb051d2256db03f380e329cc8263789bbcc653fa7cdb5e38d7b6480410a9685"
    small_checks()
    reducing()
    stack = json.loads(STACK.read_bytes())
    assert len(stack["banks"]) == 96 and stack["meta"]["unit"] == -160
    reports = {}
    for line in (TARGET / "check.txt").read_text().splitlines()[3:]:
        name, allowance, kind, *numbers = line.split()
        reports[name, allowance, kind] = tuple(map(int, numbers))
    assert len(reports) == 30
    witness_count = 0
    served_count = 0
    cli_count = 0
    for name in ("separate", "fused"):
        rows, vertices = archived(name, stack)
        vertex_set = set(vertices)
        field_bytes = stack["meta"]["weight_bytes"] + stack["meta"][name + "_xbytes"]
        for allow in ALLOWANCES:
            error = F(allow) * UNIT
            data = [(x, y * error.denominator) for x, y, _ in rows]
            source_data = [(x, y, i) for i, (x, y) in enumerate(data)]
            err = error.numerator
            reference = [data[i] for i in vertices]
            counts = []
            for kind in ("hard", "mean", "vertices"):
                hard = kind == "hard"
                if hard:
                    ids = reverse_hard(data, err)
                    installed = submitted.hard(source_data, err)
                else:
                    pool = vertices if kind == "vertices" else range(len(data))
                    ids = price_packing(data, vertices, err, pool)
                    installed, marks = submitted.cover(source_data, err, kind == "vertices")
                    assert len(marks) == len(installed)
                    check_marks(data, reference, pool, marks, err)
                    witness_count += len(marks)
                primal(data, vertices, ids, err, hard)
                primal(data, vertices, installed, err, hard)
                count = len(ids)
                assert count == len(installed)
                assert reports[name, allow, kind] == (
                    count, (count - 1).bit_length(), field_bytes * count, len(set(installed) - vertex_set))
                counts.append(count)
                if allow == "1":
                    probes, options, cli_calls = query_checks(name, kind, installed, rows, vertices, stack)
                    served_count += probes
                    cli_count += cli_calls
                    print(name, kind, "query tests", probes, "CLI options", options)
            print(name, allow, *counts)
            for i in range(len(data)):
                assert submitted.interval(source_data, vertices, i, err) == direct_interval(data, reference, i, err)
        print(name, "direct interval comparisons", len(rows) * len(ALLOWANCES))
    print("submitted price witnesses", witness_count)
    print("resident lookup probes", served_count, "CLI responses", cli_count)


if __name__ == "__main__":
    main()
