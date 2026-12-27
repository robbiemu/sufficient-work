"""Exercise the filed implementation on small cell tables with known traps."""
from io import BytesIO
from itertools import product
import sys

from replay import SERVING, audit, certify, frame, residual, skyline

sys.path.insert(0, str(SERVING / "bound"))
import screen

s = screen.s


def block(a, b):
    return [[a, a], [b, b]]


def tile(a, b):
    return [a] + [block(0, 0)]*3 + [b] + [block(0, 0)]*3


def check(rows, bias=(0, 0)):
    g = len(rows)
    wire = s.compact(g*64, 896, rows, bias)
    _, c, v, size, _ = frame(BytesIO(wire), b"SWB1")
    free, w, branches, width = residual(c, v, g)
    expected, keep, _ = certify(g, len(free), branches, width, size)
    assert screen.screen(rows, bias) == expected
    meter = s.bs.Meter()
    ref = s.solved(rows, bias, meter)
    all_pairs = []
    for weight, act in product(range(2**g), range(256)):
        costs = list(bias)
        for i, tile_i in enumerate(rows):
            for j, cell in enumerate(tile_i):
                costs[j//4] += cell[weight >> i & 1][act >> j & 1]
        all_pairs.append(tuple(reversed(costs)))
    assert skyline(all_pairs) == [(y, x) for y, x, z in ref]
    packed = s.pack_front(g*64, 896, ref)
    _, loss, masks, cost, _ = frame(BytesIO(packed), b"SWF1")
    assert cost <= expected["bound"]
    assert audit(g, free, w, branches, keep, loss, masks) == (meter.used, meter.peak)
    assert meter.used <= expected["work"] and meter.peak <= expected["peak"]
    return expected, ref, cost, meter


def stopped(rows, meter, retained=0):
    try:
        s.bs.solve(rows, meter, retained=retained)
    except s.bs.Stop:
        return
    raise AssertionError("failed to propagate Stop")


def scale_family(g):
    # Per-entry error numerators on denominator 1024, in units of 127*2**(i-4).
    rows = []
    for i in range(g):
        unit = 8*127**2 << (532+2*i-8-20)
        def cells(a, b, c, d):
            return [[a*a*unit, b*b*unit], [c*c*unit, d*d*unit]]
        rows.append([cells(0,56,896,945)]*4 + [cells(128,120,0,7)]*4)
    return rows


def main():
    for vals in product((0, 1), repeat=8):
        check([tile([vals[:2], vals[2:4]], [vals[4:6], vals[6:]])])
    print("256 binary one-tile tables, 512 full masks each, including all ties")

    # Overlapping task bits would change the feasible set.
    row = tile([[0,1],[0,1]], [[1,0],[1,0]])
    _, ref, _, _ = check([row])
    shared = skyline((row[4][0][a], row[0][0][a]) for a in (0,1))
    assert shared == [(0,1), (1,0)] and ref[0][:2] == (0,0) and len(ref) == 1
    print("One private price pair versus two with a common activation")

    rows = [tile([[0,1],[3,2]], block(1,0))]
    out, _, _, meter = check(rows)
    assert meter.used == out["work"] == 10 and meter.peak == out["peak"] == 8
    s.bs.solve(rows, s.bs.Meter(limit=10, slots=8))
    stopped(rows, s.bs.Meter(limit=9))
    stopped(rows, s.bs.Meter(slots=7))
    stopped(rows, s.bs.Meter(slots=8), retained=1)
    print("Both bounds attained at n=m=2, three resource stops propagated")

    out, _, _, _ = check([tile([[0,1],[3,2]], block(0,0))])
    assert out["weights"] == out["branches"] == 1
    rows = [tile(block(1,0), block(0,1))]*2
    out, _, _, _ = check(rows, (260,260))
    assert out["trials"] == 4 and out["counts"] == [4,4] and not out["rules"]
    print("A second sweep fixes a private bit, equal-cost swaps never exclude")

    rows = [tile(block(1,0), block(0,2)), tile(block(2,0), block(0,1))]
    out, ref, _, meter = check(rows, (260,260))
    assert out["counts"] == [4,3] and out["rules"] == [[[0,1],1]]
    assert out["width"] == 9 and out["table"] == 70 and out["bound"] == 67
    assert len(ref) == 3 and meter.used == 7 > 2*3-1
    print("Four-mask bound ties table at 70, three masks certify 67, actual work 7")

    # At activation zero, changing 01 to 10 improves first loss by one.
    # At activation one it increases first loss by two at the same second loss.
    rows[0] = tile([[3,4],[2,0]], block(0,1))
    out, ref, _, _ = check(rows, (260,260))
    assert out["status"] == "abstain" and not out["rules"]
    assert (261,262,5) in ref
    print("Conditioning a flip on activation zero alone loses an efficient pair")

    rows = [tile(block(1,0), block(0,1))]*3
    _, ref, _, meter = check(rows)
    assert (len(ref), meter.used, meter.peak) == (4,13,9)
    print("Four knots would predict only 7 admissions and 8 slots, actual 13 and 9")
    for g, tag, sizes in ((4, "smaller", (244,320)), (5, "abstain", (452,389))):
        out, ref, cost, _ = check(scale_family(g))
        assert out["status"] == tag and (cost, out["table"]) == sizes and len(ref) == 2**g
        print(g, "tiles, frontier and table", sizes, tag)
    assert screen.screen(scale_family(20), [0,0])["status"] == "cap not certified"
    print("20 active tiles refused before search")


if __name__ == "__main__":
    assert __debug__
    main()
