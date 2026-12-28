"""Rebuild expected frames, meter reservations and replies without sampling clocks."""
from fractions import Fraction as F
from functools import reduce
from gzip import decompress
from hashlib import sha256
from itertools import count, product
from json import loads
from operator import or_
from pathlib import Path
from struct import Struct
import sys
from unittest.mock import patch

X = Path(__file__).resolve().parents[2]
S = X / "serving"
C = X / "calibration"
sys.path.insert(0, str(S))
import compare

U = 1 << 532
HEADER = Struct(">4sIIIHHHH")
KINDS = ("table", "curve")
TASKS = (0, 1)
BLOCKS = (range(4), range(4, 8))


def digest(buf):
    return sha256(buf).hexdigest()


def octets(bits):
    return (bits + 7) // 8


def read_q5(buf):
    """Decode whole little-endian streams, then difference the paired switch frames."""
    records = []
    for _ in range(5):
        tag, m, k, g, u, a, v, b = HEADER.unpack_from(buf)
        assert tag == b"Q4E1" and m == 64*g and a and b
        if records:
            assert shape == (m, k)
        shape = m, k
        cut = 24 + octets(2*a)
        end = cut + octets(2*g*b)
        assert sha256(buf[:end]).digest() == buf[end:end+32]
        left = int.from_bytes(buf[24:cut], "little")
        right = int.from_bytes(buf[cut:end], "little")
        assert left >> (2*a) == right >> (2*g*b) == 0
        offsets = [((left >> (a*t)) % (1 << a)) << u for t in TASKS]
        signed = [(right >> (b*r)) % (1 << b) for r in range(2*g)]
        assert 1 not in signed
        jumps = [(w//2 * (-1)**(w%2)) << (v+219) for w in signed]
        records.append(offsets + jumps)
        buf = buf[end+32:]
    assert not buf
    base, *switch = records
    changes = [[frame[r+t] - base[r+t] for t in TASKS for frame in switch]
               for r in range(0, 2*g+2, 2)]
    return shape, (base[:2], base[2:], changes[0], changes[1:])


def shift(values):
    z = reduce(or_, map(abs, values), 0)
    return (z & -z).bit_length() - 1 if z else 0


def stream(values, signed):
    remove = shift(values)
    words = [((abs(v) >> remove)*2 + int(v < 0)) if signed else v >> remove
             for v in values]
    assert min(words) >= 0
    width = max(1, max(words).bit_length())
    data = sum(w << (width*i) for i, w in enumerate(words))
    return remove, width, data.to_bytes(octets(width*len(words)), "little")


def fields(poly):
    _, weights, active, mixed = poly
    return weights + active + [c for row in mixed for c in row]


def encode(shape, poly, points):
    """Build complete canonical byte strings independently of both codecs."""
    g = shape[0]//64
    n = len(points)
    out = {}
    for kind in KINDS:
        if kind == "curve":
            tag, size, lengths = b"SWF1", n, (2*n, n)
            left, right = [u for p in points for u in p[:2]], [p[2] for p in points]
        else:
            tag, size, lengths = b"SWB1", g, (2, 10*g+8)
            left, right = poly[0], fields(poly)
        assert (len(left), len(right)) == lengths
        s, a, x = stream(left, False)
        t, b, y = stream(right, kind == "table")
        body = HEADER.pack(tag, *shape, size, s, a, t, b) + x + y
        out[kind] = body + sha256(body).digest()
        assert len(out[kind]) == 56 + octets(a*lengths[0]) + octets(b*lengths[1])
    return out


def reduce_signs(poly):
    """Compute the extrema of the two linear derivatives over free coordinates."""
    _, weights, active, mixed = poly
    w, x = [None]*len(mixed), [None]*8

    def bounds(value, terms):
        low = high = value
        for bit, delta in terms:
            low += min(0, delta) if bit is None else bit*delta
            high += max(0, delta) if bit is None else bit*delta
        return low, high

    def fix(lo, hi):
        return 0 if lo >= 0 else 1 if hi <= 0 else None

    while True:
        before = w + x
        for j, a in enumerate(active):
            if x[j] is None:
                x[j] = fix(*bounds(a, ((b, row[j]) for b, row in zip(w, mixed))))
        for i, row in enumerate(mixed):
            if w[i] is None:
                spans = [bounds(weights[2*i+t], ((x[j], row[j]) for j in BLOCKS[t]))
                         for t in TASKS]
                w[i] = fix(min(lo for lo, hi in spans), max(hi for lo, hi in spans))
        if before == w + x:
            return w, x


def predict(poly, free):
    base, weights, _, mixed = poly
    n = 1 << free
    if n > 1_000_000:
        return None
    other = fields(poly)[len(weights):]
    high = max(base[t]+sum(v for v in weights[t::2]+other if v > 0) for t in TASKS)
    width = max(1, (high >> shift(base+fields(poly))).bit_length())
    return 56 + octets(2*n*width) + octets(n*(len(mixed)+8))


def efficient(points):
    result = []
    for p in sorted(points):
        if not result or p[1] < result[-1][1]:
            result.append(p)
    return result


def search(poly, w, x):
    """Use signed polynomial increments and full sorting for each candidate union."""
    base, weights, active, mixed = poly
    front, reservations = [], []
    for bits in product(*((0, 1) if v is None else (v,) for v in x)):
        z = sum(b << (j+len(w)) for j, b in enumerate(bits))
        a, b = [base[t]+sum(bits[j]*active[j] for j in BLOCKS[t]) for t in TASKS]
        moves = []
        for i, row in enumerate(mixed):
            dx, dy = [weights[2*i+t]+sum(bits[j]*row[j] for j in BLOCKS[t])
                      for t in TASKS]
            if w[i] == 1 or (w[i] is None and (dy, dx) < (0, 0)):
                a += dx
                b += dy
                z |= 1 << i
            if w[i] is None and dx*dy < 0:
                moves.append((F(dx, dy), i, abs(dy), abs(dx)))
        branch = [(b, a, z)]
        reservations.append((1, len(front)+1))
        for _, i, cost, gain in sorted(moves):
            n = len(branch)
            reservations.append((2*n, len(front)+3*n))
            branch = efficient(branch+[(y+cost, v-gain, mask ^ (1 << i))
                                       for y, v, mask in branch])
        if front:
            n = len(front)+len(branch)
            reservations.append((n, 2*n))
        front = efficient(front+branch)
    return front, reservations


def answers(points, g):
    """Use half ticks as integers. Assign each request to its exact interval."""
    levels = {2*y+d for y, _, _ in points for d in (-2, 0, 2)}
    levels.update(p[0]+q[0] for p, q in zip(points, points[1:]))
    assert len(levels) == 4*len(points)-1
    replies = []
    for q in sorted(levels):
        valid = [(x, y, z) for y, x, z in points if 2*y <= q]
        if valid:
            x, y, z = min(valid)
            replies.append((F(x, U), F(y, U), z % (1 << g), z >> g))
        else:
            replies.append(None)
    assert replies.count(None) == 1
    return [F(q, 2*U) for q in sorted(levels)], replies


def without_clocks(row):
    return {k: without_clocks(v) if isinstance(v, dict) else v
            for k, v in row.items() if k not in ("setup", "predict", "audit", "ns")}


def inspect(i, receipt):
    raw = (C / f"packets/{i:03}.q5").read_bytes()
    proof = loads(decompress((C / f"curves/solve-{i:03}.json.gz").read_bytes()))
    shape, poly = read_q5(raw)
    w, x = reduce_signs(poly)
    free = (w+x).count(None)
    bound = predict(poly, free)
    points, charges = search(poly, w, x)
    assert points == list(map(tuple, proof["curve"]["new"]))
    assert len(points) <= 1 << free
    wire = encode(shape, poly, points)
    assert len(wire["curve"]) <= bound
    q, gold = answers(points, len(w))
    for rotation in (0, 1):
        r = receipt["rows"][168*rotation+i]
        expected = dict(i=i, rotation=rotation, shape=list(shape), original=len(raw),
                        queries=len(q), knots=len(points), limit=bound)
        for kind in KINDS:
            expected[kind] = dict(bytes=len(wire[kind]), digest=digest(wire[kind]),
                                  work=sum(u for u, v in charges), peak=max(v for u, v in charges))
            assert set(r[kind]["ns"]) == {"build", "integrity", "load", "lookup"}
            times = [r["setup"], r["predict"], r[kind]["audit"], *r[kind]["ns"].values()]
            assert all(type(t) is int and t >= 0 for t in times)
        assert expected == without_clocks(r)
    return shape, wire, points, q, gold, charges, free


def replay(bank, receipt):
    """Run the original path with a call counter in place of the clock."""
    bs = compare.s.bs
    run, reserve, solve = compare.run, bs.Meter.reserve, bs.solve
    seen, charges = [], []
    paired_inputs = None

    def record(meter, n, need):
        charges.append((n, need))
        return reserve(meter, n, need)

    def tracked(kind, dims, rows, bias, queries):
        nonlocal paired_inputs
        rotation, i = divmod(len(seen)//2, 168)
        assert kind == KINDS[(rotation+i+len(seen)) % 2]
        shape, wire, points, q, gold, expected, _ = bank[i]
        assert dims == shape and queries == q
        if len(seen) % 2:
            assert (rows, bias) == paired_inputs
        else:
            paired_inputs = rows, bias
        charges.clear()
        with patch.object(bs, "solve", wraps=solve) as solver:
            result = run(kind, dims, rows, bias, queries)
            assert solver.call_count == 1
            assert solver.call_args.args[0] == rows
        buf, reader, replies, _ = result
        assert charges == expected and buf == wire[kind]
        assert reader.points == points and replies == gold
        seen.append(len(q))
        return result

    with patch.object(compare, "ns", count().__next__), patch.object(compare, "run", tracked), \
            patch.object(bs.Meter, "reserve", record):
        replayed, _ = compare.experiment()
    assert len(seen) == 672
    for replayed_row, captured in zip(replayed["rows"], receipt["rows"], strict=True):
        assert without_clocks(replayed_row) == without_clocks(captured)
    print("calls, checked replies, mismatches", len(seen), sum(seen), 0)


def accounting(receipt):
    rows = receipt["rows"]
    print("maps knots queries q5 table curve certified smaller work peak")
    for group in (rows[:14], rows[14:168], rows[:168]):
        print(len(group), *(sum(r[k] for r in group) for k in ("knots", "queries", "original")),
              *(sum(r[k]["bytes"] for r in group) for k in KINDS),
              sum(r["limit"] < r["table"]["bytes"] for r in group),
              sum(r["curve"]["bytes"] < r["table"]["bytes"] for r in group),
              sum(r["table"]["work"] for r in group), max(r["table"]["peak"] for r in group))
    calls = [r for r in rows if r["i"] >= 14]
    print("ns ledger, comparison prep, optional bound", receipt["ledger_ns"],
          *(sum(r[k] for r in calls) for k in ("setup", "predict")))
    print("comparison ns build integrity load lookup sum audit")
    for kind in KINDS:
        sums = [sum(r[kind]["ns"][k] for r in calls)
                for k in ("build", "integrity", "load", "lookup")]
        print(kind, *sums, sum(sums), sum(r[kind]["audit"] for r in calls))
    for stages in (("build", "integrity", "load", "lookup"), ("load", "lookup")):
        totals = [[sum(r[kind]["ns"][k] for k in stages) for kind in KINDS] for r in calls]
        assert all(a != b for a, b in totals)
        print(stages[0], "through replies, slower frontier on",
              [r["i"] for r, (a, b) in zip(calls, totals) if b > a])


if __name__ == "__main__":
    assert __debug__
    assert digest((S / "SHA256SUMS").read_bytes()) == "ee2c2fdfb35cbad1e938f89c125811ede75ec3ea9855d6a6a80bc1d4e1e4b3dc"
    receipt = loads((S / "saved/pairs.json").read_bytes())
    assert len(receipt["rows"]) == 336
    bank = [inspect(i, receipt) for i in range(168)]
    for k in KINDS:
        rebuilt = b"".join(m[1][k] for m in bank)
        assert rebuilt == (S / f"saved/{k}.bin").read_bytes()
        print(k, len(rebuilt), digest(rebuilt))
    replay(bank, receipt)
    print("fixed, one knot", sum(b[-1] == 0 for b in bank), sum(len(b[2]) == 1 for b in bank))
    accounting(receipt)
