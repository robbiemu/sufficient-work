"""Check the physical boundary family, a tied optimum and a small slot failure."""
from fractions import Fraction as F
from struct import pack, unpack

from check import C, U, encode, predict, reduce_signs
import boundary
import service as s


def quantize(source, divisor, cap):
    """All nonzero scales here are exact binary16 after clipping."""
    for x in source:
        raw = pack(">f", x)
        assert raw[2:] == bytes(2) and unpack(">f", raw)[0] == x  # BF16
    scale = F(max(map(abs, source)), divisor) or F(1)
    scale = min(F(65504), max(F(1, 1 << 24), scale))
    assert unpack(">e", pack(">e", scale))[0] == scale
    out = []
    for x in source:
        a, r = divmod(abs(x), scale)
        code = a + int(2*r > scale or (2*r == scale and a%2))
        out.append(min(code, cap)*scale*(-1 if x < 0 else 1))
    return out


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def cell(row, col):
    errors = [[dot(quantize(row, d, 7), quantize(col, e, 127))-dot(row, col)
               for e in (127, 128)] for d in (7, 8)]
    costs = [[8*U*x*x for x in pair] for pair in errors]
    assert all(x.denominator == 1 for pair in costs for x in pair)
    return errors, [list(map(int, pair)) for pair in costs]


def physical():
    rows = []
    for i in range(20):
        d = F(2)**(i-4)
        row = [7*d, 7*d/8]
        for divisor in (7, 8):
            assert quantize(row, divisor, 7) == [7*7*d/divisor, 7*d/divisor]
        e1, first = cell(row, [127, 0])
        e2, second = cell(row, [0, 127])
        assert all(a*a < b*b for a, b in e1)
        assert [[x/(127*d) for x in pair] for pair in e2] == [
            [F(1, 8), F(15, 128)], [0, -F(7, 1024)]]
        rows.append([first]*4+[second]*4)
    d = 1 << 16
    assert quantize([7*d, 7*d//8], 7, 7)[0] - 7*d == -224
    zero = cell([0, 0], [127, 0])[1]
    padded = rows+[[zero]*8]*56
    assert padded == boundary.family(76, 20)
    assert s.predict(padded, [0, 0]) is None
    assert (1 << 20) > s.bs.STATES == 1_000_000
    print("20 active, 76 total, efficient pairs", 1 << 20, "search omitted")
    print("tile 21 divisor 7 clips scale 65536 to 65504, first coordinate error -224")
    return rows


def polynomial(rows):
    """Finite differences of the total loss on single and paired bit flips."""
    g = len(rows)

    def value(t, i=-1, j=-1):
        return sum(row[p][int(r == i)][int(p == j)] for r, row in enumerate(rows)
                   for p in range(4*t, 4*t+4))

    offsets = [value(t) for t in (0, 1)]
    weights = [value(t, i)-offsets[t] for i in range(g) for t in (0, 1)]
    active = [value(j//4, j=j)-offsets[j//4] for j in range(8)]
    mixed = [[value(j//4, i, j)-offsets[j//4]-weights[2*i+j//4]-active[j]
              for j in range(8)] for i in range(g)]
    return offsets, weights, active, mixed


def enumerate_masks(rows):
    g, c = len(rows), 32*127**2*(U//256)
    points = []
    for w in range(1 << g):
        on = sum(4**i for i in range(g) if not (w >> i) & 1)
        off = (4**g-1)//3-on
        first = c*49*off//64
        seconds = [c*on//64, c*(49*off+14400*on)//(1 << 20)]
        total = [0, 0]
        mask = w
        for j in range(8):
            cost, bit = min((sum(row[j][(w >> i) & 1][x] for i, row in enumerate(rows)), x)
                            for x in (0, 1))
            mask |= bit << (g+j)
            total[j//4] += cost
        assert total == [first, min(seconds)]
        assert mask >> g == (240 if seconds[1] < seconds[0] else 0)
        points.append((total[1], total[0], mask))
    points.sort()
    assert all(p[0] < q[0] and p[1] > q[1] for p, q in zip(points, points[1:]))
    return points


def family():
    physical_rows = physical()
    print("tiles knots table curve bound")
    for g in range(1, 9):
        rows = physical_rows[:g]
        poly = polynomial(rows)
        points = enumerate_masks(rows)
        wire = encode((64*g, 896), poly, points)
        assert rows == boundary.family(g)
        assert wire["table"] == s.compact(64*g, 896, rows, [0, 0])
        assert wire["curve"] == s.pack_front(64*g, 896, points)
        assert s.load(wire["table"], s.bs.Meter()).points == points
        w, x = reduce_signs(poly)
        bound = predict(poly, (w+x).count(None))
        assert s.predict(rows, [0, 0]) == bound >= len(wire["curve"])
        assert (len(wire["curve"]) < len(wire["table"])) == (g <= 4)
        print(g, len(points), len(wire["table"]), len(wire["curve"]), bound)


def controls():
    # One nonzero weight row. Only the first eight task-one columns are nonzero.
    err, costs = cell([7, -4, 0], [4, 7, 127])
    assert err == [[0, 0], [-F(49, 8), -F(49, 8)*F(127, 128)]]
    rows = [[costs]+[[[0, 0], [0, 0]]]*7]
    assert s.bs.direct(rows, 0, 0) == s.bs.direct(rows, 0, 1) == (0, 0)
    assert s.solved(rows, [0, 0], s.bs.Meter()) == [(0, 0, 2)]
    print("physical tie at zero loss, joint mask returned 2, smallest optimal mask 0")

    for i in (5, 9, 131):
        shape, records = s.pk.parse((C / f"packets/{i:03}.q5").read_bytes())
        rows, bias = s.pk.restore(records)
        table = s.compact(*shape, rows, bias)
        reader = s.load(table, s.bs.Meter())
        curve = s.pack_front(*shape, reader.points)
        print(f"{i:03} knots table curve bound", len(reader.points), len(table), len(curve),
              s.predict(rows, bias))
        if i == 5:
            try:
                s.load(table, s.bs.Meter(slots=2))
            except s.bs.Stop as exc:
                assert exc.args[0] == dict(used=1, extra=2, slots=3, peak=1)
                print("005 two slots give Stop before a three-slot transition")
            else:
                raise AssertionError("missed slot limit")
        if i == 9:
            for b, expected in (("54.2", (0, 61)), ("54.4", (1, 204))):
                u, v, w, a = reader.query(F(b))
                assert (w, a) == expected
                print("009 budget, losses, masks", b, f"{float(u):.8f}", f"{float(v):.8f}", w, a)


if __name__ == "__main__":
    assert __debug__
    family()
    controls()
