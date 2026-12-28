"""Independent standard-library checks. Run from the project root with Python 3.11."""
from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
files = Path(__file__).with_name("inputs.sha256").read_text().splitlines()
for line in files:
    digest, path = line.split("  ", 1)
    assert sha256(Path(path).read_bytes()).hexdigest() == digest, path
print("Pinned inputs", len(files))

sys.path.insert(0, str(Path("artifacts/tc-overnight/shared").resolve()))
import joint_menu as jm

ALL = ("00", "01", "10", "11")
POLICIES = (("00",), ("00", "01"), ("00", "10"), ("00", "11"), ALL)


def counts():
    # In the e_j, 2 e_j menu, y_j = (3/2 + z_j)e_j realizes these
    # scores. The diagonal is nonzero for every integer z_j tested.
    options = list(product(range(3), repeat=2))[1:]
    seen = set()
    cases = 0
    for r in range(4):
        for cols in product(options, repeat=r):
            dots = {(0, 0)}
            for u, v in cols:
                dots = {(a + u*z, b + v*z) for a, b in dots for z in range(-4, 5)}
            use = [any(c[i] for c in cols) for i in range(2)]
            def bits(a, b):
                return f"{int(a > 0)}{int(b > 0)}"
            all_bits = {bits(a, b) for a, b in dots}
            strict = {bits(a, b) for a, b in dots if (a or not use[0]) and (b or not use[1])}
            predicted = jm.possible(cols)
            assert set(predicted) == all_bits == strict, cols
            seen.add(predicted)
            cases += 1
    assert seen == set(POLICIES)
    print("Count matrices", cases, "distinct policy sets", len(seen), "ties and strict scores agree")


def assignments(table):
    for m in range(1 << len(table)):
        costs = [row[m >> i & 1] for i, row in enumerate(table)]
        yield sum(b for a, b in costs), sum(a for a, b in costs), m


def pareto(full):
    # Decide dominance directly, including canonical witness at equal loss.
    return sorted(set(p for p in full if not any(
        q[:2] != p[:2] and q[0] <= p[0] and q[1] <= p[1] or
        q[:2] == p[:2] and q[2:] < p[2:] for q in full)))


def fixture(zero, one, u=(0, 1), v=(0, 1)):
    # The first row in each tile carries its costs. Zero costs pad the tile.
    rows = []
    for row in zero:
        rows.extend([row] + [[(0, 0), (0, 0)]]*63)
    base = pareto(list(assignments(zero)))
    raw = "".join(f"{b} {a} {m:x}\n" for b, a, m in base)
    old = dict(pos=0, layer=0, name="synthetic", w_bits=64*len(zero)*28, x_bits=64*40,
               costs=dict(rows=rows, unit=u[0], gcd=u[1]),
               results=dict(tiled=dict(deterministic=[[b, a, f"{m:x}"] for b, a, m in base],
                                       deterministic_sha256=sha256(raw.encode()).hexdigest())))
    extra = dict(tiles=one, unit=v[0], gcd=v[1])
    units, tables, left = jm.assemble(old, extra)
    return old, extra, units, tables, left


def receipt(extra, units, result, allowed=ALL, covered=True):
    return dict(extra=extra, units=units, result=result, allowed=list(allowed), covered=covered)


def binary_tables():
    rng = Random(6041)
    cases = requests = cap_stops = 0
    for n in range(1, 6):
        for _ in range(6):
            both = [[[(rng.randrange(8), rng.randrange(8)) for j in range(2)]
                     for i in range(n)] for d in range(2)]
            ticks = [(rng.randrange(-8, 1), rng.randrange(1, 10)) for d in range(2)]
            old, extra, units, tables, base = fixture(*both, *ticks)
            scales = [F(2)**e * g for e, g in ticks]
            step = F(2)**units["unit"] * units["gcd"]
            assert jm.rational_unit(units) == step > 0
            full = {}
            for k in ALL:
                x, y = map(int, k)
                costs = [[(both[x][i][j][0]*scales[x], both[y][i][j][1]*scales[y])
                          for j in range(2)] for i in range(n)]
                full[k] = list(assignments(costs))
            for allowed in POLICIES:
                result = jm.solve(tables, base, allowed)
                assert result["complete"]
                assert result["peak"] <= 1_000_000
                for k, rows in result["arms"].items():
                    assert [(b*step, a*step, int(m, 16)) for b, a, m in rows] == pareto(full[k])
                candidates = [(b, a, k, m) for k in allowed for b, a, m in full[k]]
                want = pareto(candidates)
                assert [(b*step, a*step, k, int(m, 16)) for b, a, k, m in result["steps"]] == want
                saved = receipt(extra, units, result, allowed)
                middle = (base[0][0] + base[-1][0])*step/2
                assert jm.query(old, saved, "middle") == jm.query(old, saved, str(middle))
                for threshold in sorted({p[0] for p in candidates} | {middle, want[0][0]-step/2}):
                    answer = jm.query(old, saved, str(threshold))
                    feasible = [p for p in candidates if p[0] <= threshold]
                    if not feasible:
                        assert answer["status"] == "infeasible"
                    else:
                        value = min(p[1] for p in feasible)
                        winning = [p for p in feasible if p[1] == value]
                        assert answer["status"] == "optimal"
                        assert (F(answer["second"]), F(answer["first"]), answer["activation"],
                                int(answer["weight_mask_hex"], 16)) == min(winning)
                        assert answer["optimal_batches"] == sorted({p[2] for p in winning})
                    requests += 1
                charged = 3 + sum(s["expanded"] for s in result["stages"].values())
                charged += sum(map(len, result["arms"].values()))
                assert charged == result["expanded"]
                assert jm.solve(tables, base, allowed, expansions=charged) == result
                for amount in (0, 1, charged-1):
                    stopped = jm.solve(tables, base, allowed, expansions=amount)
                    assert not stopped["complete"] and stopped["expanded"] <= amount
                    assert jm.query(old, receipt(extra, units, stopped), "first")["status"] == "unknown"
                    cap_stops += 1
                cases += 1
    print("Seed 6041 cases", cases, "physical budget queries", requests, "capped", cap_stops)


def tie_boundary():
    # Exact values on a single 64-output group with one nonzero row.
    row = (F(1), F(127, 128), F(1))
    assert abs(F(1, 7) - F(585, 4096)) < F(1, 2*8192)
    assert abs(F(1, 127) - F(129, 16384)) < F(1, 2*131072)
    weights = (7*F(585, 4096), F(7, 8))
    vectors = (127*F(129, 16384), F(127, 128))
    for q, scale in zip(weights, (F(585, 4096), F(1, 8))):
        assert all(min(7, round(c/scale))*scale == q for c in row)
    # G has diagonal 1/x, 1/y, 1 and only one off-diagonal entry G13 = t.
    # The transformed activation columns equal their selected words.
    for x, y, q in product(vectors, vectors, weights):
        p, r = row[0]/x, row[1]/y
        t = 3*q - p - r - row[2]
        def dist(w):
            return sum((c-w)**2 for c in (p, r, row[2]+t))
        assert dist(q) < dist(sum(weights)-q)
    def menu(v):
        return [[tuple(int((32*(c - w*v)**2)*(1 << 47)) for c in row[:2]) for w in weights]]
    old, extra, units, tables, base = fixture(*map(menu, vectors), (-47, 1), (-47, 1))
    got = jm.solve(tables, base, ALL)
    assert len(got["steps"]) == 1
    data = receipt(extra, units, got)
    first = jm.query(old, data, "first")
    later = jm.query(old, data, "middle")
    assert first["optimal_batches"] == ["01"] and later["optimal_batches"] == ["00", "01"]
    assert first["first"] == later["first"] and F(first["budget"]) < F(later["budget"])
    relaxed = jm.query(old, dict(data, covered=False), "middle")
    assert relaxed["status"] == "lower bound" and relaxed["lower_first"] == first["first"]
    print("One W4A8 step", first["budget"], first["optimal_batches"],
          "old midpoint", later["budget"], later["optimal_batches"])


def limits_and_trust():
    zero = [[(10, 10), (10, 10)]]*2
    one = [[(1, 0), (0, 1)], [(2, 0), (0, 2)]]
    old, extra, units, tables, base = fixture(zero, one)
    result = jm.solve(tables, base, ALL)
    exact = jm.query(old, receipt(extra, units, result), "1")
    assert exact["first"] == "2"
    # A trusted result must include the full curves. A missing interior point
    # can preserve all endpoint checks, witness costs and the stored merge.
    missing = deepcopy(result)
    assert missing["arms"]["11"].pop(1) == [1, 2, "1"]
    assert missing["steps"].pop(1) == [1, 2, "11", "1"]
    jm.validate(tables["11"], jm.decode(missing["arms"]["11"]))
    wrong = jm.query(old, receipt(extra, units, missing), "1")
    assert wrong["status"] == "optimal" and wrong["first"] == "3"
    print("Omitted interior point passes lookup checks, true first loss 2, returned 3")
    # The three preceding arms each have one point, so the last must
    # accommodate a transition from two states with a six-slot check.
    for k in range(10):
        bound = 2048 + 8*k
        capped = jm.solve(tables, base, ALL, resident=bound)
        assert capped["complete"] == (k >= 9)
        if k:
            assert capped["peak"] <= bound
        else:
            assert capped["peak"] == 2049 and capped["stop"] == "saved curve size"
    print("At artificial resident 2048 the saved baseline is refused with peak 2049")
    print("Resident cutoff with conservative reserve, first success at", 2048 + 8*9)


if __name__ == "__main__":
    counts()
    binary_tables()
    tie_boundary()
    limits_and_trust()
