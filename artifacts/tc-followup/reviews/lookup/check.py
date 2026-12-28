"""Check archived global lookup without running any curve solver."""

from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
import subprocess
import sys
from unittest import TestCase

ROOT = Path(__file__).resolve().parents[4]
NEW = ROOT / "artifacts/tc-followup/frontier"
OLD = ROOT / "artifacts/tc-overnight"
NAMES = ("separate", "fused")
UNIT = F(1, 1 << 160)
MANIFEST = (OLD / "SHA256SUMS").read_bytes()
PINS = {p: h for h, p in (s.split("  ", 1) for s in MANIFEST.decode().splitlines())}


def archived(name):
    raw = (OLD / "shared" / name).read_bytes()
    assert sha256(raw).hexdigest() == PINS["shared/" + name]
    return json.loads(raw)


def receipts():
    setup, *logs = map(json.loads, (NEW / "timing.jsonl").read_text().splitlines())
    assert setup["driver"] == sha256((NEW / "run.py").read_bytes()).hexdigest()
    result = {}
    for name in (*NAMES, "penalty"):
        log, = [x for x in logs if x["case"] == name]
        raw = (NEW / "receipts" / (name + ".json")).read_bytes()
        assert log["status"] == "complete" and sha256(raw).hexdigest() == log["sha256"]
        body = json.loads(raw)
        checksum = body.pop("sha256")
        assert body["case"] == name and body["driver"] == setup["driver"]
        assert body["snapshot"] == sha256(MANIFEST).hexdigest()
        canonical = json.dumps(body, separators=(",", ":"), sort_keys=True) + "\n"
        assert sha256(canonical.encode()).hexdigest() == checksum
        result[name] = body["result"]
    return result


def bank_data(stack):
    banks = stack["banks"]
    assert stack["meta"]["unit"] == -160 and len(banks) == 96
    assert [i for bank in banks for i in bank["ids"]] == list(range(168))
    prices = {}
    for bank in banks:
        for i in bank["ids"]:
            rec = archived(f"private/private-{i:03}.json")
            assert rec["pos"] == i and rec["bank"] == bank["bank"]
            assert rec["covered"] and rec["result"]["complete"]
            scale = rec["units"]["gcd"] << (rec["units"]["unit"] + 160)
            for arm in rec["allowed"]:
                assert arm in ("00", "01", "10", "11")
                for b, a, mask in rec["result"]["arms"][arm]:
                    key = i, arm, int(mask, 16)
                    assert key not in prices
                    prices[key] = b * scale, a * scale
        for name in NAMES:
            menu = bank["curves"][name]
            assert menu and all(x[0] < y[0] and x[1] > y[1] for x, y in pairwise(menu))
            for b, a, words in menu:
                if name == "fused":
                    assert len({arm for arm, _ in words}) == 1
                costs = [prices[i, arm, mask] for i, (arm, mask) in zip(bank["ids"], words, strict=True)]
                assert (b, a) == tuple(map(sum, zip(*costs)))
    assert len(prices) == stack["meta"]["masks"] == 2241
    sizes = [sum(b["activation"] * (len(b["ids"]) if p == "separate" else 1) for b in banks)
             for p in NAMES]
    assert sizes == [stack["meta"][p + "_xbytes"] for p in NAMES]
    assert sizes[0] - sizes[1] == 4137984
    print("168 archived projections", len(prices), "permitted masks, activation bytes", *sizes)
    return banks


def decode(tag, menus):
    """Consume least significant digits first, including one-choice banks of radix one."""
    for radix, menu in menus:
        tag, j = divmod(tag, radix)
        assert j < len(menu)
        yield j
    assert tag == 0


def reprice(points, menus):
    """Check each witness and rule out a better single-bank move within its plateau."""
    tight = 0
    for i, (b, a, tag) in enumerate(points):
        sb = sa = 0
        move = None
        for j, (_, menu) in zip(decode(tag, menus), menus, strict=True):
            y, x = menu[j][:2]
            sb += y
            sa += x
            if j + 1 < len(menu):
                entry = (menu[j + 1][0] - y, menu[j + 1][1] - x)
                if move is None or entry < move:
                    move = entry
        assert (sb, sa) == (b, a)
        if i + 1 == len(points):
            assert move is None
        else:
            d, c, _ = points[i + 1]
            assert move is not None and (d - b, c - a) <= move
            tight += (d - b, c - a) == move
    return tight


def curve(name, stack, receipt):
    data = (NEW / "tables" / (name + ".txt.gz")).read_bytes()
    raw = gzip.decompress(data)
    assert sha256(raw).hexdigest() == receipt["curve_sha256"]
    points = []
    for line in raw.splitlines(keepends=True):
        y, x, code = line.split()
        b, a, tag = int(y), int(x), int(code, 16)
        assert line == ("%d %d %x\n" % (b, a, tag)).encode("ascii")
        assert min(b, a, tag) >= 0
        assert not points or (points[-1][0] < b and points[-1][1] > a)
        points.append((b, a, tag))
    assert len(points) == receipt["points"] and F(receipt["unit"]) == UNIT
    menus = []
    for bank in stack["banks"]:
        menu = bank["curves"][name]
        radix = 1
        while radix < len(menu):
            radix *= 2
        menus.append((radix, menu))
    assert points[0][0] == receipt["minimum_second"] == sum(m[0][0] for _, m in menus)
    tight = reprice(points, menus)
    old = stack["answers"][name]
    hull = [(b, a, int(t, 16)) for b, a, t in old["expected"]]
    assert len(hull) == receipt["hull_points"] == 222 and set(hull) <= set(points)
    assert [hull[0], hull[-1]] == [points[0], points[-1]]
    encoded = "".join("%d %d %x\n" % row for row in hull).encode("ascii")
    assert sha256(encoded).hexdigest() == receipt["hull_sha256"] == old["mixed_sha256"]
    for (b, a, _), (d, c, _) in pairwise(hull):
        u, v = a - c, d - b
        assert min(u, v) > 0
        assert u*b + v*a == sum(min(u*y + v*x for y, x, _ in m) for _, m in menus)
    print(name, len(data), "gzip bytes,", len(raw), "raw bytes,", len(points), "rows,",
          sum(len(m) for _, m in menus), "bank entries,", tight, "single-bank transitions in value")
    return points, menus


def check_midpoint(name, rows, menus, receipt, q):
    cert = archived("fused/point-" + name + ".json")
    assert cert["stack"] == PINS["shared/fused/stack.json"] and cert["policy"] == name
    assert cert["result"]["status"] == "optimal"
    assert F(cert["budget"]) == q == F(receipt["midpoint"]["budget"])
    index = max(i for i, (b, _, _) in enumerate(rows) if b <= q)
    b, a, tag = rows[index]
    assert list(decode(tag, menus)) == cert["result"]["witness"]
    assert (b, a) == (cert["result"]["second"], cert["result"]["first"])
    end = rows[index + 1][0]
    assert q < F(cert["check"]["strict_upper"]) <= end
    assert receipt["midpoint"] == dict(second=b, first=a, budget=str(q), before=end)


def common(curves, receipt, q):
    events = {}
    for name, rows in curves.items():
        for point in rows:
            events.setdefault(point[0], {})[name] = point
    times = sorted(events)
    assert sum(len(e) == 2 for e in events.values()) == 0
    active, cells, digest = {}, [], sha256()
    for left, end in pairwise(times + [None]):
        active.update(events[left])
        if len(active) < 2:
            continue
        (_, s, t), (_, f, u) = (active[p] for p in NAMES)
        assert f > s
        right = "null" if end is None else str(end)
        digest.update(f"[{left},{right},{f-s},{t},{u}]\n".encode("ascii"))
        cells.append(dict(left=str(UNIT*left), before=None if end is None else str(UNIT*end),
                          delta=str(UNIT*(f-s))))
    assert len(times) - len(cells) == 7059

    def delta(cell):
        return F(cell["delta"])

    mid = next(c for c in reversed(cells) if F(c["left"]) <= q*UNIT)
    assert receipt == dict(cells=len(cells), cells_sha256=digest.hexdigest(), budget=str(q*UNIT),
                           minimum=min(cells, key=delta), maximum=max(cells, key=delta),
                           midpoint=mid, tail=cells[-1])
    print(len(cells), "common cells, zero coincident breaks,", digest.hexdigest())
    print("minimum, midpoint, maximum", *(receipt[k]["delta"] for k in ("minimum", "midpoint", "maximum")))


def queries(lookup, curves, menus, banks, q, penalty):
    book = lookup.Book()
    assert book.curves == curves and book.middle == q*UNIT
    below, above = "102620.553494854774", "102620.553494854775"
    assert float(below) == float(above)
    assert F(below) < curves["fused"][0][0]*UNIT < F(above)
    tests = {"middle", str(q*UNIT), "-1/2", "0", "102621", "308110/3", "1e100", below, above}
    for rows in curves.values():
        for i, (b, _, _) in enumerate(rows):
            boundary = rows[i+1][0] if i+1 < len(rows) else None
            assert lookup.run.locate(rows, b) == (rows[i], boundary)
            assert lookup.run.locate(rows, b-F(1, 3)) == (rows[i-1] if i else None, b)
        cuts = [rows[i][0] for i in (0, 1, len(rows)//2, -2, -1)]
        cuts += [F(penalty[k][p])/UNIT for k in ("minimum", "maximum", "midpoint")
                 for p in ("left", "before") if penalty[k][p] is not None]
        tests.update(str((x+d)*UNIT) for x in cuts for d in (-F(1, 3), 0, F(1, 3)))
    current = dict.fromkeys(NAMES, -1)
    for budget, text in sorted((q*UNIT if t == "middle" else F(t), t) for t in tests):
        expected = {}
        for name, rows in curves.items():
            i = current[name]
            while i+1 < len(rows) and rows[i+1][0]*UNIT <= budget:
                i += 1
            current[name] = i
            answer = expected[name] = dict(case=name, second_budget=str(budget),
                                           minimum_second=str(rows[0][0]*UNIT), status="infeasible")
            if i < 0:
                continue
            b, a, tag = rows[i]
            actions = []
            for j, bank in zip(decode(tag, menus[name]), banks, strict=True):
                words = bank["curves"][name][j][2]
                actions += [[k, arm, "0x%x" % m] for k, (arm, m) in zip(bank["ids"], words, strict=True)]
            assert len(actions) == 168
            end = str(rows[i+1][0]*UNIT) if i+1 < len(rows) else None
            answer.update(status="optimal", second=str(b*UNIT), first=str(a*UNIT), before=end, actions=actions)
        if min(current.values()) >= 0:
            expected["extra_first_loss"] = str(F(expected["fused"]["first"]) - F(expected["separate"]["first"]))
        assert book.query(text) == expected
        if text in ("-1/2", below, above):
            raw = subprocess.check_output([sys.executable, "-B", str(NEW / "lookup.py"), "--", text])
            assert json.loads(raw) == expected
            print(text, *(expected[name]["status"] for name in NAMES))
    print(len(tests), "full responses checked, including 3 CLI queries")
    bare = subprocess.run([sys.executable, "-B", str(NEW / "lookup.py"), "-1/2"], capture_output=True)
    assert bare.returncode == 2 and b"-1/2" in bare.stderr
    if sys.get_int_max_str_digits() == 4300:
        with TestCase().assertRaisesRegex(ValueError, "4300"):
            book.query("1e-4300")


def controls(lookup):
    test = TestCase()
    malformed = b"0 5 00\n"
    with test.assertRaises(AssertionError):
        lookup.check_wire(malformed, dict(curve_sha256=sha256(malformed).hexdigest(), points=1))
    parts = [(0, [(0, 4, []), (1, 3, []), (2, 0, [])], 0, 2)]
    for tag in (-1, 3, 4):
        with test.assertRaises((IndexError, AssertionError)):
            lookup.run.fusion.readback(parts, tag)
    menus = [(2, [(0, 3), (2, 0)]), (2, [(0, 2), (1, 0)])]
    full = b"0 5 0\n1 3 2\n2 2 1\n3 0 3\n"
    short = full.replace(b"2 2 1\n", b"")
    record = dict(curve_sha256=sha256(full).hexdigest(), points=4)
    with test.assertRaises(AssertionError):
        lookup.check_wire(short, record)
    rows = lookup.check_wire(short, dict(curve_sha256=sha256(short).hexdigest(), points=3))
    assert reprice(rows, menus) == 2
    assert min(a+x for b, a in menus[0][1] for y, x in menus[1][1] if b+y <= 2) == 2
    assert min(a for b, a, _ in rows if b <= 2) == 3
    print("omission control at budget 2 gives 3 on the shortened table, true minimum 2")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    records = receipts()
    stack = archived("fused/stack.json")
    banks = bank_data(stack)
    curves, menus = {}, {}
    for name in NAMES:
        curves[name], menus[name] = curve(name, stack, records[name])
    q = F(curves["separate"][0][0] + curves["separate"][-1][0], 2)
    for name in NAMES:
        check_midpoint(name, curves[name], menus[name], records[name], q)
    common(curves, records["penalty"], q)
    sys.path.insert(0, str(NEW))
    import lookup
    queries(lookup, curves, menus, banks, q, records["penalty"])
    controls(lookup)
