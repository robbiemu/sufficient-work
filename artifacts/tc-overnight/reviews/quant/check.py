"""Independent exact oracles for the pinned shared-weight trial. See review.md."""
import bisect
import hashlib
import importlib.util
import itertools
import math
import os
from pathlib import Path
import random
import sys
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Run without -O")
sys.dont_write_bytecode = True
for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else "artifacts/tc-overnight")
PINS = {
    "plans/shared.md": "6ad98b56c050bf09ee627ff8c312bd50e068097593f7e560dd89cb8720d16fae",
    "shared/dyadic.py": "d1ebe7d8abc37668b60de7e0320b5ca69da596dca60794ed9c29e468ef7ebb9e",
    "shared/frontier.py": "037ec0bd2a4ac6289590400a02c5db3639c01ae8eef915f1a6c683edd2b50cd6",
}
for relative, digest in PINS.items():
    assert hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() == digest, relative


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "shared" / (name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


dy, fr = load("dyadic"), load("frontier")


def rejected(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError("Invalid input accepted")


# BF16 ticks are 2^-133, half ticks are 2^-24. No floating casts for decisions.
def ticks(code, bits):
    exponent, fraction = divmod(code, 1 << bits)
    if not exponent:
        return fraction
    return ((1 << bits) + fraction) << (exponent - 1)


BF = [ticks(w, 7) for w in range(0x7f80)]
BF_INDEX = {v: i for i, v in enumerate(BF)}
HF = [ticks(w, 10) for w in range(0x7c00)]
DELTA = 133 - 24
GRIDS = [(7, 7), (7, 8), (127, 127)]
MULTIPLES = {k: [(v * k) << DELTA for v in HF] for _, k in GRIDS}
ONE = 1 << 133


def scale_word(maximum, k):
    if maximum == 0:
        return 0x3c00
    grid = MULTIPLES[k]
    right = bisect.bisect_left(grid, maximum, lo=1)
    if right == 1 or right == len(grid):
        return min(right, len(grid) - 1)
    return min((right - 1, right), key=lambda i: (abs(maximum - grid[i]), i % 2))


def encode(row, peak, k):
    word = scale_word(max(map(abs, row)), k)
    scale = HF[word] << DELTA
    out = []
    for value in row:
        q, r = divmod(abs(value), scale)
        if 2*r > scale or (2*r == scale and q % 2):
            q += 1
        out.append((-1 if value < 0 else 1) * min(q, peak))
    return out, word


def as_array(rows):
    return np.ldexp(np.asarray(rows, dtype=np.float64), -133)


def check_encoding(rows, peak, k):
    ref = [encode(r, peak, k) for r in rows]
    codes = [p[0] for p in ref]
    words = [p[1] for p in ref]
    q, sw, meta = dy.quantize(dy.checked(as_array(rows)), peak, k)
    assert q.dtype == np.int8 and q.tolist() == codes
    assert sw.tolist() == [HF[w] for w in words]
    assert meta["gram_bits"] == (4 if peak == 7 else 8)*len(rows[0]) + 16
    # Reference serialization is signed byte per code, then little-endian half.
    blob = bytes(v % 256 for r in codes for v in r) + b"".join(
        w.to_bytes(2, "little") for w in words)
    digest = hashlib.sha256(blob).hexdigest()
    assert dy.code_id(q, sw) == digest
    return ref, q, sw, digest


def check_scales():
    assert len(BF_INDEX) == len(BF) == 32640
    for v in (float("nan"), float("inf"), -float("inf"), 2.0**128,
              2.0**-134, 3.0*2.0**-134, 1 + 2.0**-8):
        rejected(dy.checked, [[v]])
    for bad in ([], [1.0], [[]], [[[1.0]]]):
        rejected(dy.checked, bad)
    assert np.signbit(dy.checked([[-0.]])[0, 0])
    # The plan supplies BF16. General inputs may lose information at coercion.
    assert int(dy.checked([[2**60 + 1]])[0, 0]) == 2**60
    for peak, k in GRIDS:
        by_scale = {}
        ties = [0, 0]
        grid = MULTIPLES[k]
        extremes = [0, 0]
        for start in range(0, len(BF), 512):
            rows = []
            for i in range(start, min(start + 512, len(BF))):
                u, prev = BF[i], BF[max(0, i-1)]
                rows.append([u, -u, prev, -prev, 0])
                if i:
                    word = scale_word(u, k)
                    by_scale[word] = u
                    extremes[0] += u < grid[1]
                    extremes[1] += u > grid[-1]
                    h = bisect.bisect_left(grid, u)
                    if 1 < h < len(grid) and 2*u == grid[h] + grid[h-1]:
                        assert word % 2 == 0
                        ties[int(word == h)] += 1
            check_encoding(rows, peak, k)
        # All distinct reachable (scale, half-code boundary) pairs. Include
        # adjacent BF16 values, both signs, plus the first two exterior ties.
        pairs = [0, 0, 0]
        rows = []
        for word, u in by_scale.items():
            half = HF[word] << (DELTA-1)
            for r in range(peak + 2):
                v = (2*r + 1)*half
                if v > u or v not in BF_INDEX:
                    continue
                pairs[max(0, r-peak+1)] += 1
                idx = BF_INDEX[v]
                low = BF[idx-1]
                high = BF[idx+1] if u > v else u
                rows.append([u, -u, v, -v, low, -low, high, -high])
                if len(rows) == 512:
                    check_encoding(rows, peak, k)
                    rows = []
        if rows:
            check_encoding(rows, peak, k)
        print(f"grid {peak}/{k}: maxima={len(BF)} scales={len(by_scale)} "
              f"ties_down_up={ties} outside_scale_range={extremes} "
              f"code_ties_interior_outer1_outer2={pairs}")
    # These two fields do not count changes by saturation after rounding
    # or all ties in the raw ratios. This does not affect the selected codes.
    _, _, meta = dy.quantize(np.array([[8.]]), 7, 7)
    assert meta["saturated"] == 1 and round(F(4096, 585)) == 7
    _, _, meta = dy.quantize(np.array([[8.5*2.**-24]]), 7, 8)
    assert meta["ties"] == 0
    print("metadata examples: 8 at /7 exceeds endpoint but rounds to 7; "
          "8.5*2^-24 at /8 is a raw tie excluded after clipping")


def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def represented_dot(w, x):
    return F(dot(w[0], x[0])*HF[w[1]]*HF[x[1]], 1 << 48)


def power(exp):
    return F(2)**int(exp)


def check_products(w, x1, x2, tiles):
    x = x1 + x2
    wa, xa = as_array(w), as_array(x)
    target = [[F(dot(r, c), 1 << 266) for c in x] for r in w]
    values, exp, rec = dy.exact_target(wa, xa)
    assert exp <= -48
    assert [[v*power(exp) for v in row] for row in values.tolist()] == target
    xr, qx, sx, x_digest = check_encoding(x, 127, 127)
    true_rows = [[] for r in w]
    for k in (7, 8):
        wr, qw, sw, _ = check_encoding(w, 7, k)
        values = dy.decoded(qw, sw, qx, sx, exp)
        for i, row in enumerate(wr):
            errors = []
            for j, col in enumerate(xr):
                candidate = represented_dot(row, col)
                assert values[i, j]*power(exp) == candidate
                errors.append((target[i][j] - candidate)**2)
            true_rows[i].append([sum(errors[:len(x1)]), sum(errors[len(x1):])])
    normalized = None
    for tile in tiles:
        info = dy.costs(wa, xa[:len(x1)], xa[len(x1):], tile=tile)
        assert info["x_sha256"] == x_digest
        assert info["sizes"] == [len(w), len(w[0]), len(x1), len(x2)]
        unit = info["gcd"] * power(info["unit"])
        costs = info["rows"]
        assert [[[v*unit for v in pair] for pair in r] for r in costs] == true_rows
        assert math.gcd(*(v for r in costs for p in r for v in p)) in (0, 1)
        if any(v for r in costs for p in r for v in p):
            assert normalized is None or normalized == (unit, costs)
            normalized = unit, costs
        else:
            assert info["gcd"] == 1
        for piece in info["pieces"]:
            first = piece["first"]
            for k, data in zip((7, 8), piece["choices"], strict=True):
                _, _, _, digest = check_encoding(w[first:first+piece["count"]], 7, k)
                assert digest == data["code_sha256"]
    return unit, costs, rec


def check_arithmetic():
    z = [0]*5
    check_products([z, z], [z, z], [z, z, z], [1, 2])
    hi = BF[-1]
    special = [[hi, 1, -hi, -1, BF[127]], [hi, -hi, hi, -hi, 1],
               [ONE, 2*ONE, -ONE, 0, -8*ONE], z, [0, 1, 2, 3, 4]]
    _, _, info = check_products(special, [[hi, 1, hi, -1, 1], z],
                                [[1, 1, 1, 1, 1], [BF[128]]*5, special[0]], [1, 2, 5])
    assert info["exact_gemms"] > 50
    # A d=2048 dot of lifted digits with absolute sum close to 2^53.
    high = (255 << 6)*ONE
    dense = [high]*2047 + [ONE]
    alternate = [v if i % 2 else -v for i, v in enumerate(dense)]
    _, _, bound = check_products([dense, alternate], [dense], [alternate], [2])
    assert bound == {"digit_bits": 21, "exact_gemms": 1}
    near = 2047*(255 << 13)**2 + 128**2
    assert 2**52 < near < 2**53
    rng = random.Random(1408)
    widths = (1, 3, 7, 16, 17, 64, 127, 128, 129, 896, 4864)
    for d in widths:
        def row():
            return [rng.choice(BF)*rng.choice((1, -1)) for _ in range(d)]
        check_products([row() for _ in range(4)], [row() for _ in range(2)],
                       [row() for _ in range(3)], [1, 3])
    print(f"scalar products: zero, extremes ({info['exact_gemms']} digit GEMMs), "
          f"near-bound sum {near}, seeded widths {widths}")


# Enumerate complete encodings directly on the ORIGINAL rows. Ordinal mask
# equals sum(bit at group g times 2^g). No additive shift reduction here.
def exhaustive(rows, width):
    count = (len(rows)+width-1)//width
    outputs = []
    for bits in itertools.product((0, 1), repeat=count):
        mask = sum(bit*2**i for i, bit in enumerate(bits))
        choices = [row[bits[i//width]] for i, row in enumerate(rows)]
        a, b = map(sum, zip(*choices))
        outputs.append((b, a, mask))
    outputs.sort(key=lambda p: p[2])
    # Direct dominance checks. Among equal coordinates use least mask.
    pareto = sorted(p for p in outputs if not any(
        q[:2] != p[:2] and q[0] <= p[0] and q[1] <= p[1] or
        q[:2] == p[:2] and q[2] < p[2] for q in outputs))
    # Exclude both unsupported points and non-vertex points on a segment.
    vertices = [(b, a, m) for b, a, m in pareto if not any(
        x*(d-b)+y*(b-c) <= a*(d-c)
        for c, x, _ in outputs if c < b for d, y, _ in outputs if d > b)]
    return outputs, pareto, vertices


def oracle(outputs, budget):
    # Exact LP by exhaustive singletons and all chords crossing the budget.
    n, den = budget.numerator, budget.denominator
    allowed = [(a, b, m) for b, a, m in outputs if b*den <= n]
    if not allowed:
        return None, None
    det = min(allowed)
    best, denom = det[0], 1
    over = [(b, a) for b, a, _ in outputs if b*den > n]
    for a, b, _ in allowed:
        for y, x in over:
            if x >= a:
                continue
            value = a*(y*den-n) + x*(n-b*den)
            div = (y-b)*den
            if value*denom < best*div:
                best, denom = value, div
    return det, F(best, denom)


def query(outputs, det, mixed, budget):
    best, optimum = oracle(outputs, budget)
    chosen = fr.at(det, budget)
    randomized = fr.at(mixed, budget, True)
    if best is None:
        assert chosen is None and randomized is None
        return
    assert chosen == (F(best[0]), ((best[2], F(1)),))
    for value, distribution in (chosen, randomized):
        assert isinstance(value, F)
        assert 1 <= len(distribution) <= 2
        assert all(isinstance(w, F) and w > 0 and 0 <= m < len(outputs)
                   for m, w in distribution)
        assert sum(w for _, w in distribution) == 1
        assert sum(outputs[m][1]*w for m, w in distribution) == value
        assert sum(outputs[m][0]*w for m, w in distribution) <= budget
    assert randomized[0] == optimum
    assert sum(outputs[m][0]*w for m, w in randomized[1]) == min(budget, mixed[-1][0])


def check_table(rows, width=1, emit=False):
    outputs, det, mixed = exhaustive(rows, width)
    table = fr.grouped(rows, width)
    assert [fr.evaluate(table, m) for m in range(len(outputs))] == outputs
    base, shifts = fr.reduce_choices(table)
    assert base == det[0]
    assert len(shifts) == sum((a-x)*(b-y) < 0 for (a,b),(x,y) in table)
    points, info = fr.deterministic(base, shifts)
    assert points == det
    assert info["expanded"] == 2*sum(info["sizes"][:-1])
    assert fr.expected(base, shifts) == mixed
    assert fr.hull(points) == mixed
    budgets = {det[0][0]-1, outputs[0][0], outputs[-1][0],
               det[-1][0]+1, F(det[0][0]+det[-1][0], 2)}
    for b, _, _ in det:
        budgets.update((b, b-F(1, 65537), b+F(1, 65537)))
    for left, right in zip(det, det[1:]):
        budgets.add(F(left[0]*37 + right[0]*24, 61))
    for budget in sorted(budgets):
        query(outputs, det, mixed, budget)
    if emit:
        report = fr.summarize(rows, width, emit=True)
        assert report["completed"] and report["expanded"] == info["expanded"]
        assert report["absmax"] == outputs[0][:2]
        assert report["clipped"] == outputs[-1][:2]
        assert report["conflicts"] == len(shifts)
        for field, curve in (("deterministic", det), ("expected", mixed)):
            assert [(b, a, int(m, 16)) for b, a, m in report[field]] == curve
            key = "mixed" if field == "expected" else field
            assert report[key+"_sha256"] == hashlib.sha256(
                "".join(f"{b} {a} {m:x}\n" for b, a, m in curve).encode()).hexdigest()
        assert len(report["probes"]) == 6
        for budget, rand, fix in report["probes"]:
            best, optimum = oracle(outputs, F(budget))
            assert rand == (None if optimum is None else str(optimum))
            assert fix == (None if best is None else str(best[0]))
    return len(budgets)


def check_conflict():
    w = [[8*ONE, ONE], [16*ONE, 4*ONE]]
    x1, x2 = [[127*ONE, 0]], [[0, 127*ONE]]
    unit, rows, _ = check_products(w, x1, x2, [1, 2])
    assert unit == F(127**2, 512**2)
    assert rows == [[[1, 5329], [262144, 0]], [[4, 85264], [1048576, 0]]]
    check_table(rows, emit=True)
    check_table(rows, width=64, emit=True)
    outputs, det, mixed = exhaustive(rows, 1)
    assert det == [(0, 1310720, 3), (5329, 1048577, 2),
                   (85264, 262148, 1), (90593, 5, 0)]
    assert mixed == det[:2] + det[3:]
    assert fr.at(det, 85264) == (F(262148), ((1, F(1)),))
    assert fr.at(mixed, 85264, True) == (F(262163, 4), ((2, F(1, 16)), (0, F(15, 16))))
    assert (0, 5) not in {p[:2] for p in outputs}
    # Hull and feasibility alone would not detect the missing deterministic point.
    assert fr.hull(mixed) == mixed
    fr.verify_choice(fr.grouped(rows, 1), 85264, fr.at(mixed, 85264))
    assert fr.at(mixed, 85264)[0] > fr.at(det, 85264)[0]
    print(f"BF16 conflict: unit={unit} Pareto(B,A,mask)={det}")
    print("B=85264: deterministic 262148 (mask 1); expected 262163/4 "
          "(mask 2 with 1/16, mask 0 with 15/16)")
    _, large, _ = check_products(w*32+w[:1], x1*32, x2*32, [13, 64])
    check_table(large, width=64, emit=True)
    assert len(fr.grouped(large, 64)) == 2
    print("65-output, 32+32-column end-to-end grouping with a short tile passed")


def check_frontier():
    rejected(fr.grouped, [((0, 1), (1, 0))], 0)
    rejected(fr.reduce_choices, [((0, 1), (-1, 0))])
    rejected(fr.reduce_choices, [((0, 1), (1.5, 0))])
    for mask in (-1, True, 2, 0.5):
        rejected(fr.evaluate, [((0, 1), (1, 0))], mask)
    cases = checks = 0
    # Every three-group table with each of its 12 costs independently binary.
    for costs in itertools.product((0, 1), repeat=12):
        rows = [(costs[i:i+2], costs[i+2:i+4]) for i in range(0, 12, 4)]
        checks += check_table(rows)
        cases += 1
    print(f"binary costs: {cases} tables, {checks} budgets")
    big = 2**500
    examples = [
        # Two distinct slopes indistinguishable as binary64.
        [((big-1, 0), (0, big)), ((big, 0), (0, big+1))],
        # Equal rates and opposite bit orientations, duplicate objective vectors.
        [((0, 1), (1, 0)), ((1, 0), (0, 1)), ((2, 0), (0, 2))],
        [((0, 0), (0, 0))]*4,
        [((2, 0), (0, 1)), ((3, 0), (0, 3))],
    ]
    for rows in examples:
        check_table(rows, emit=True)
    rng = random.Random(98123)
    checks = 0
    for i in range(120):
        width = (1, 2, 3, 64)[i % 4]
        count = rng.randrange(1, 6)*width + rng.randrange(1, width+1)
        top = [4, 127, 2**91, 2**250, 2**900][i % 5]
        rows = [((rng.randrange(top), rng.randrange(top)),
                 (rng.randrange(top), rng.randrange(top))) for _ in range(count)]
        checks += check_table(rows, width=width, emit=True)
    print(f"targeted ties/duplicates/unsupported/close slopes and 120 seeded "
          f"tables, {checks} seeded budgets")


def check_caps():
    base, shifts = fr.reduce_choices([((2, 0), (0, 1)), ((3, 0), (0, 3))])
    points, info = fr.deterministic(base, shifts, memory=6, work=6)
    assert info == {"sizes": [1, 2, 4], "expanded": 6}
    for memory, work, before, expanded in [(2, 6, 1, 0), (6, 1, 1, 0),
                                            (5, 6, 2, 2), (6, 5, 2, 2)]:
        try:
            fr.deterministic(base, shifts, memory=memory, work=work)
        except fr.ResourceLimit as exc:
            report = exc.args[0]
            assert (report["before"], report["expanded"]) == (before, expanded)
            assert report["worst_resident"] == 3*before
        else:
            raise AssertionError("no cap refusal")
    assert fr.deterministic(base, [], memory=1, work=0)[0] == [base]
    print("pre-expansion checks: memory and work pass at equality, refuse one below")

    # Peak hull length is not bounded by the final number of exposed points.
    groups = [((164, 0), (0, 165)), ((117, 0), (0, 40)), ((178, 0), (0, 193))]
    _, det, final = exhaustive(groups, 1)
    assert len(det) == 8 and len(fr.hull(det[:7])) == 5
    assert fr.hull(det) == final and len(final) == 4
    print("temporary hull: 5 points after 7 inputs, 4 points after all 8")

    # Finite BF16 inputs yielding exactly proportional rows. Zero padding to
    # any d>=2 leaves both the scales and all errors unchanged.
    weights = [[8*ONE, ONE], [16*ONE, 2*ONE]]
    _, pair, _ = check_products(weights, [[127*ONE, 0]]*32, [[0, 127*ONE]]*32, [2])
    assert pair[0] == [[1, 5329], [262144, 0]]
    assert pair[1] == [[4*x for x in p] for p in pair[0]]
    multipliers = [4 if 3 <= i <= 1009 or i == 2922 else 1 for i in range(4864)]
    rows = [pair[v == 4] for v in multipliers]
    base, shifts = fr.reduce_choices(rows)
    assert shifts == [(5329*v, 262143*v, i) for i, v in enumerate(multipliers)]
    # Equal rates preserve input order. All prefix subset sums from 0 to
    # the prefix total are attainable if each v is at most previous total+1.
    # This counts exact work without actually expanding 50 million states.
    sizes = [1]
    for v in multipliers:
        assert v <= sizes[-1]
        sizes.append(sizes[-1]+v)
    row_work = 2*sum(sizes[:-1])
    assert row_work == 50_000_000 and max(sizes[:-1])*3 < 1_000_000
    _, short = fr.deterministic(*fr.reduce_choices(rows[:70]))
    assert short["sizes"] == sizes[:71]
    # For tiles, independently count all distinct subset sums, then run DP.
    possible = {0}
    tile_sizes = [1]
    for i in range(0, len(rows), 64):
        amount = sum(multipliers[i:i+64])
        possible |= {s+amount for s in possible}
        tile_sizes.append(len(possible))
    tile_points, tile = fr.deterministic(*fr.reduce_choices(fr.grouped(rows, 64)))
    assert tile["sizes"] == tile_sizes and tile["expanded"] == 65_210
    assert [(b, a) for b, a, _ in tile_points] == [
        (5329*s, 262144*sum(multipliers)-262143*s) for s in sorted(possible)]
    print(f"per-projection counterexample: row work {row_work} (proved by prefix counts), "
          f"tile work {tile['expanded']} (run), combined {row_work+tile['expanded']}")


if __name__ == "__main__":
    check_scales()
    check_arithmetic()
    check_conflict()
    check_frontier()
    check_caps()
    print("PASS for arithmetic and frontiers on these inputs. Combined cap is not enforced by the two calls.")
