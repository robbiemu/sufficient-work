"""Run with python3.11 -B from the project root. All examples are synthetic."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

bundle = Path(__file__).resolve().parent
for line in (bundle / "inputs.sha256").read_text().splitlines():
    digest, name = line.split(maxsplit=1)
    assert sha256(Path(name).read_bytes()).hexdigest() == digest, name
sys.path.insert(0, str(Path("artifacts/tc-overnight/t").resolve()))
import any_radius as ar
import selection_cell as sc
from theory.query_sweep import columns, positive


def hinge(sample, height):
    """Tabulate the shift bound by omitted IDs. Propagate needed heights first."""
    def alternatives(n, edges, drop):
        kept = n - drop
        if not edges or kept < 2 or not drop:
            return
        if edges <= comb(n-1, 2):
            yield edges, 0
        if edges >= n-1:
            yield edges - n + 1, kept - 1

    goal = 505, 64 - sample
    needed = {64: {goal: height}}
    for n in range(64, 0, -1):
        prev = needed[n-1] = {}
        for (e, q), h in needed[n].items():
            for f, shift in alternatives(n, e, q):
                prev[f, q-1] = max(h, prev.get((f, q-1), 0))
                if h > shift:
                    prev[f, q] = max(h-shift, prev.get((f, q), 0))

    layer = {}
    for n in range(65):
        prior, layer = layer, {}
        for (e, q), h in needed.pop(n).items():
            opts = []
            for f, shift in alternatives(n, e, q):
                omit = prior[f, q-1]
                keep = [0]*shift + prior.get((f, q), [0])
                opts.append([omit[z] + keep[z] for z in range(h+1)])
            if not opts:
                factor = comb(n, q)
                paid = 0 if q else e
                row = [factor*max(0, z-paid) for z in range(h+1)]
            else:
                row = opts[0] if len(opts) == 1 else list(map(max, *opts))
            layer[e, q] = row
    return layer[goal][height]


def bounds():
    a, b = hinge(32, 61), hinge(56, 195)
    assert (a, b) == (1185067062696872321, 13682550)
    risk = Q(a, 13*comb(64, 32)) + Q(b, 12*comb(64, 56))
    assert risk < Q(1, 20)
    for m in range(32, 65):
        C = comb(m, 2)
        h = max(z for z in range(C+1)
                if 496*z <= 48*C or z+2016-C <= 504 or
                (m >= 56 and 1540*z <= 183*C))
        assert ar.threshold(m) == h
    print("Hinge bounds", a, b)
    print("Risk at most", risk, "slack", Q(1, 20)-risk, "33 thresholds")


def sweep():
    # Every linear difference with endpoint values in {-2, ..., 2}.
    # Check isolated ties, endpoint-only refusals and the adjacent open cells.
    tests = 0
    for a, b, c, d in product(range(-2, 3), repeat=4):
        points = {Q(0), Q(1)}
        for x, y in ((a, b), (c, d)):
            if x*y < 0:
                points.add(Q(x, x-y))
        times = sorted(points)

        def disagree(t):
            return ((1-t)*a+t*b >= 0) != ((1-t)*c+t*d >= 0)

        expected = Q(1), True
        for idx, t in enumerate(times):
            if disagree(t):
                expected = t, False
                break
            if t < 1 and disagree((t+times[idx+1])/2):
                expected = t, True
                break
        h, f = ({7: (0, 0), 2: (x, y-x)} for x, y in ((a, b), (c, d)))
        cap, bad, _ = ar.limit(h, f, 0)
        assert cap == expected
        assert (bad is None) == (cap == ar.COMPLETE)
        if bad:
            assert disagree(bad[0]) and bad[1] == 1
        tests += 1
    print("Affine pair sweeps", tests)


def cells():
    # A binary four-column bank gives a boundary only at 0, 1/5, 1/3 or 1.
    # At a losing vertex, the pair difference is -1 and its row sum is 0, 1
    # or 2. A zero vertex gap can also lose by priority at 1.
    phases = [(0, 1), (1, 10), (1, 5), (1, 4), (1, 3), (2, 3), (1, 1)]
    tests = 0
    for rows in product(product(range(2), repeat=4), repeat=3):
        orders = []
        for p, q in phases:
            vertices = []
            for j in range(4):
                weights = [q-p]*4
                weights[j] += 4*p
                scores = [sum(x*y for x, y in zip(row, weights)) for row in rows]
                vertices.append(sorted(range(3), key=lambda i: (-scores[i], i)))
            orders.append(vertices)
        for k in (1, 2):
            winners = set(orders[0][0][:k])
            expected = Q(1), True
            for z, batch in enumerate(orders):
                if any(set(v[:k]) != winners for v in batch):
                    expected = Q(*phases[z-z%2]), bool(z%2)
                    break
            assert sc.bound(dict(enumerate(rows)), k)[:2] == (winners, expected)
            tests += 1
    # Opposing priority constraints at a common interior endpoint.
    tab = {0: [0, 4, 0, 0], 1: [2]*4, 2: [4, 0, 0, 0]}
    assert sc.audit(tab, 1)[1] == (Q(1, 3), False)
    assert sc.audit({0: [1, 0], 1: [0, 1]}, 1)[1] == (Q(0), True)
    assert sc.audit({0: [0, 0], 1: [0, 1]}, 1)[1] == (Q(1), False)
    assert sc.breaks(sc.EMPTY)["bits"] == 37
    print("Binary four-column banks and cutoffs", tests, "mixed ties OK")


def numerical():
    # Check every two-by-two Gram in this alphabet using a scalar quadratic.
    tests = 0
    for a, b, c, d in product(range(-2, 3), repeat=4):
        slope, curve = b+c-2*a, a-b-c+d
        best = min(a, d)
        if 0 < -slope < 2*curve:
            best = min(best, Q(a)-Q(slope*slope, 4*curve))
        assert sc.smallest([[a, b], [c, d]])[0] == best
        tests += 1
    # A singular Gram with dependent rows. The midpoint of the first two
    # references has zero norm. All four rays avoid that point.
    G = [[1, -1, 0, 0], [-1, 1, 0, 0], [0, 0, 1, 1], [0, 0, 1, 1]]
    assert all(positive(G, j, Q(1)) for j in range(4))
    assert sc.smallest(G)[0] == 0
    G = [[int(i == j) - Q(1, 4) for i in range(4)] for j in range(4)]
    for shift in (Q(1, 2**1074), Q(0), -Q(1, 2**1074)):
        assert sc.smallest([[v+shift for v in row] for row in G])[0] == shift
    # A feasible tiny gap is erased by left-to-right rounding.
    eps = 2.0**-57
    dots = [[0.0]*5, [0., .25, eps, -.25, 0.]]
    bank = columns(dots, [1., 1.], [0, 1])
    assert (.25+eps)-.25 == 0 and sc.bound(bank, 1)[0] == {1}
    assert sc.bound(bank, 1)[1] == (Q(1, 1+2**57), False)
    print("Two-reference Gram minima", tests, "singular and tiny gaps OK")


def replay():
    """Inject synthetic data at the reader boundary. No panel or draw is read."""
    from contextlib import redirect_stdout
    from io import StringIO
    import json
    from unittest.mock import patch

    ids = list(range(64))
    d = {"final": ["toy"]}
    draws = {"indices": {"toy": ids}, "dt": 0.0}
    panel = {"idx": 0, "subject": "toy", **{k: {"rows": [[1.0]]*64} for k in ar.MODES}}
    G = [[float(i == j) for j in range(4)] for i in range(4)]
    hashes = {Path(name).name: pin for pin, name in
              (line.split(maxsplit=1) for line in (bundle / "inputs.sha256").read_text().splitlines())}
    def digest(path):
        if path.suffix == ".json":
            return sha256(json.dumps(data[path.name], sort_keys=True).encode()).hexdigest()
        return hashes[path.name]

    def table(order):
        return [[0.]+[float(-order.index(i))/64]*4 for i in ids]

    data = {"query-draws.json": draws, "final-00.json": panel}
    request = data["four-00.json"] = {
        "idx": 0, "subject": "toy", "canonical": digest(Path("final-00.json")),
        "query_grams": {k: {"four": G} for k in ar.MODES}, "dots": {"head": table(ids)}}

    def entry(*flags):
        log = StringIO()
        with redirect_stdout(log), patch.object(sys, "argv", ["fixture", "--count", "1",
                                                              "--clock", "fixture.json", *flags]):
            ar.run()
        return json.loads(log.getvalue())

    with patch.multiple(ar, setup=lambda: d, configuration=lambda _: draws, digest=digest,
                        read=lambda path: data[path.name]):
        for x in [28, 29]:
            top = [63, 62, 61, 60, 59, 58, 57, 56, x]
            order = top + [i for i in ids if i not in top]
            request["dots"]["full"] = table(order)
            assert sum(i > j for i, j in combinations(order, 2)) == 476+x
            assert sum(i > j for i, j in combinations(order[4:], 2)) == 230+x
            task = ar.trial(0, d, draws, [])
            assert task["overclaim"] == (x == 29)
            assert task["tests"]["60"]["interval"] == ar.record(ar.COMPLETE if x == 28 else ar.EMPTY)
            assert all(v["first_stage"] == 32 for v in task["policies"].values())
        # Invalid only at t=1 on ray zero. The optional policy withholds all.
        request["query_grams"]["head"]["four"] = [[0.0]*4] + G[1:]
        z = ar.trial(0, d, draws, [])["policies"]["center"]
        assert z["fixed32"] and not z["pass32"] and not z["approved"]
        request["query_grams"]["head"]["four"] = G
        request["dots"]["full"] = table(ids[::-1])
        receipt = data["fixture.json"] = entry("--measure")
        outcome = entry()["results"]["policies"]["center"]
        assert (outcome["reached"], outcome["fallback"], outcome["full"], outcome["head"]) == (60,4,64,0)
        receipt["decisions"] = "changed"
        try:
            entry()
        except AssertionError:
            pass
        else:
            raise AssertionError("replay accepted a changed decision receipt")
    print("Synthetic 60/64 boundaries 258/504 and 259/505, norm guard, fallback and receipt OK")

    request["dots"]["full"] = table(ids)
    request["choices"] = {"sets": {"four_"+k: ids[:16] for k in ar.MODES}}
    request["metrics"] = {"four_head": {"rank": {"overlap": 16}, "centered": None,
                                         "passed": {"top": True, "direction": False}}}
    with patch.multiple(sc, digest=digest, read=lambda path: data[path.name]):
        good = sc.task(0, d)
        assert good["targets"] == {"recall": True, "direction": False}
        request["choices"]["sets"]["four_head"] = ids[1:17]
        mismatch = sc.task(0, d)
        assert not mismatch["eligible"] and not any(mismatch["targets"].values())
        assert mismatch["full"] == sc.breaks(sc.ALL_WEIGHTS)
        cost = sc.summary([good, mismatch])["counts"]["1"]
        assert [cost[x+"_direct_rows"] for x in ("recall", "direction", "full_only")] == [64,128,0]
    print("Undefined direction, mismatched center and full-only comparator OK")


if __name__ == "__main__":
    bounds()
    sweep()
    cells()
    numerical()
    replay()
