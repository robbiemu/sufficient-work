"""Single-row counterfactuals on the retained Pythia Gram summaries only."""
import sys
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path
from math import isclose
import cap

X = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(X/"scales"))
from panels import (TASKS, TAGS, FRESH, IDS, REPORT, SEL, Panel, paths, load,
                    query, order, scores, combine, compare, unpack)


def chosen(panel, n):
    ref = load(paths(panel.task)[1])
    layers = len(panel.layers)
    assert ref["groups"] == ["head", "embedding", "final"] + [
        z+str(i) for i in range(layers) for z in ("attn", "mlp")]
    def energy(a):
        return query(unpack(a), n)
    weights = list(map(energy, ref["grams"]))
    assert min(weights) >= 0
    p = [0]
    for depth in range(layers):
        if 10*sum(weights[i] for i in p) >= 9*sum(weights):
            return depth, combine([(1, unpack(ref["grams"][i])) for i in p])
        if not depth:
            p.append(2)
        p.extend([len(weights)-2-2*depth, len(weights)-1-2*depth])
    return layers, panel.full


def masks(panel, tag):
    n = TAGS[tag]
    old = panel.rec[tag]["test"]
    for name, part in [("head", panel.head), ("all", combine([(1, panel.head), (1, panel.key)]))]:
        yield name, None, part, old[name]
    model, key = panel.task.split("-")
    file = ("fresh-" if key in FRESH else "energy-")+model+".json"
    before = load(SEL/"results"/file)["rows"][tag][key]
    check = before["methods"]["chosen"]
    depth, part = chosen(panel, n)
    assert depth == before["info"]["selected_depth"]
    assert (part is panel.full) == (check["pre"] == "query")
    yield "suffix", depth, part, dict(first=check["selected"], reference=check["reference"],
                                    **check["target"])


def pairing(row, cols):
    return 4*sum(row[i] for i in cols)-sum(row[:64])


def verify(panel, tag, part, old):
    n = TAGS[tag]
    a, b = order(part, n), order(panel.full, n)
    discord, hits, cos, raw = compare(a, b, panel.full)
    assert old["first"] == a[:16] and old["reference"] == b[:16]
    assert (old["m"], old["overlap"]) == (discord, hits)
    for x, z in ((cos, old["cos"]), (raw, old["raw"])):
        assert isclose(x, z, rel_tol=2e-12, abs_tol=2e-12)
        assert (x >= .8) == (z >= .8)
    return set(a[:16]), b, dict(discord=discord, hits=hits, passed=cos>=.8)


class PanelStats:
    def __init__(self, full, part, n, S, order_full):
        self.g = full
        self.u = combine([(1, full), (-1, part)])
        self.S = tuple(sorted(S))
        self.F = order_full
        self.t = scores(full, n)
        self.h = scores(part, n)
        self.v = scores(self.u, n)
        self.vv = query(self.u, n)
        self.V = [a for a, _ in self.v]
        assert self.vv > 0 and all(b > 0 for _, b in self.v)
        @lru_cache(maxsize=3)
        def base(cols):
            return tuple([pairing(row, cols) for row in mat[:64]] for mat in [full, self.u])
        self.base = base

    def cut(self, j):
        # If j is a winner the next row enters the first 16.
        return self.F[16 if j in self.F[:16] else 15]

    def gap(self, j):
        a, b = self.t[self.cut(j)]
        return a*abs(a) > -self.vv*b if j in self.S else a*abs(a) < self.vv*b

    def constants(self, j, inside):
        sign = 1 if inside else -1
        Y = [i for i in self.F if i != j][:16-inside]+([j] if inside else [])
        c, d = 4*int(j in self.S)-1, 4*inside-1
        px, ax = self.base(self.S)
        py, by = self.base(tuple(Y))
        rr = self.v[j][1]
        def sub(ac, bd, ij):
            return ac-c*bd-d*ij+c*d*rr
        def gram(x, y):
            return (pairing(x, self.S)-2*c*ax[j]+c*c*rr,
                    pairing(y, Y)-2*d*by[j]+d*d*rr,
                    sub(pairing(x, Y), by[j], ax[j]))
        a, b = self.t[self.cut(j)]
        return c, d, cap.Data(*gram(px, py), *gram(ax, by),
            sign*(pairing(self.V, self.S)-c*self.V[j]),
            sign*(pairing(self.V, Y)-d*self.V[j]), self.vv, rr,
            sign*a, b, sign*self.h[j][0], self.t[j][1])

    def inspect(self, j, full_check):
        branches = [self.constants(j, e) for e in [0, 1]]
        first, result = 0, []
        for factor in (1, 2, 4, 8, 16, 32, 64):
            fails = False
            legal = 0
            for e, (c, d, box) in enumerate(branches):
                rr = factor**2*box.rr
                z = cap.vector(box._replace(rr=rr, norm=box.norm-box.rr+rr))
                along = [cap.axial(z, c, d, side) for side in (-1, 1)]
                legal += sum(v is not None for v in along)
                fails |= False in along
                if factor == 1 and full_check:
                    verdict = ("failure" if False in along else
                               "empty" if all(v is None for v in along) else
                               "same" if c==d and self.S==tuple(sorted(
                                   [i for i in self.F if i != j][:16-e]+([j] if e else []))) else
                               cap.certify(z, c, d))
                    result.append(verdict)
            assert legal == 2
            if fails:
                first = factor
                break
        return first, result


def run_task(panel, tag, name, depth, part, old):
    S, F, metrics = verify(panel, tag, part, old)
    row = dict(task=panel.task, tag=tag, name=name, depth=depth, **metrics)
    if part is panel.full:
        return row | dict(direct=True)
    u = PanelStats(panel.full, part, TAGS[tag], S, F)
    a, b = u.t[F[15]]
    y, z = u.t[F[16]]
    gap = a*abs(a)<u.vv*b and y*abs(y)>-u.vv*z
    critical = [i for i in IDS if u.gap(i)]
    assert not gap or len(critical) == 64
    row.update(direct=False, gap=gap, critical=critical)
    if not metrics["passed"]:
        return row
    probes = [u.inspect(i, True) for i in IDS]
    same = [i for i, (_, branches) in enumerate(probes) if "failure" in branches]
    factors = [f for f, _ in probes]
    assert {i for i, f in enumerate(factors) if f==1} <= set(same)
    return row | dict(same=same, factors=factors, branches=["".join(b[0] if b!="same" else "a"
                                         for b in choices) for _, choices in probes])


def runs(tasks=TASKS):
    report = load(REPORT)
    for task in tasks:
        panel = Panel(task, report)
        for tag in TAGS:
            for name, depth, part, old in masks(panel, tag):
                yield run_task(panel, tag, name, depth, part, old)


def summary(rows):
    for tag in TAGS:
        for name in ("head", "all", "suffix"):
            where = [q for q in rows if q["tag"]==tag and q["name"]==name]
            active = [q for q in where if not q["direct"]]
            good = [q for q in active if q["passed"]]
            print(tag, name, "panels", len(where), "routed", len(where)-len(active),
                "pass", len(good), "rank", sum(q["discord"]<=504 for q in active),
                "gap all", sum(q["gap"] for q in active), "gap passed", sum(q["gap"] for q in good))
            def counts(size):
                totals = [size(q) for q in good]
                return sum(totals), min(totals, default=0), totals.count(64)
            print("  J sum/min/all", counts(lambda q:len(q["critical"])),
                "same", counts(lambda q:len(q["same"])))
            for t in (1,2,4,8,16,32,64):
                print("  axial <=%2d"%t, counts(lambda q:sum(0<w<=t for w in q["factors"])))
            print("  cases", sorted(Counter(i for q in good for b in q["branches"] for i in b).items()))


if __name__ == "__main__":
    assert __debug__
    rows = list(runs())
    print(json.dumps(rows, sort_keys=True, separators=(",", ":")))
