"""Audit the retained dyadic panels. Reuse the gate's angle and purchase primitives."""
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, isqrt
from pathlib import Path
import sys

X = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(X / "gate"))
from rule import Pilot

IDS = range(64)
GRID = (0, 16, 24, 32, 40, 48, 56, 60, 62, 63)
ALL = (0, *range(16, 64))
FRESH = ("bool", "math", "extract", "same")
TASKS = FRESH + tuple(f"{k}{i}" for k in ("common", "quartz", "wiki", "program") for i in (1, 2, 3))


def add(blocks):
    a = [[0]*68 for _ in range(68)]
    for (i, j), terms in zip(combinations_with_replacement(range(68), 2), zip(*blocks, strict=True), strict=True):
        a[i][j] = a[j][i] = sum(terms)
    return a


def panels():
    def load(name):
        with gzip.open(X / "selection" / (name+".json.gz")) as f:
            return json.load(f)

    def ticks(block):
        values = [v*(1 << 192) for v in block]
        assert all(v == int(v) for v in values)
        return list(map(int, values))

    for model, key in product(("70", "160"), TASKS):
        task = model+"-"+key
        ref = load("fresh/"+task+"-reference-reference" if key in FRESH else "transfer/"+task)
        lines = load("depth/"+task)
        assert ref["ids"] == list(range(68)) and lines["names"][0] == "key"
        blocks = list(map(ticks, ref["grams"]))
        full = add(blocks)
        head = add(blocks[:1])
        keys = add([blocks[0]]+[ticks(layer[0]) for layer in lines["grams"]])
        for tag, q in (("single", range(64, 65)), ("average", range(64, 68))):
            def energy(g):
                return sum(g[i][j] for i in q for j in q)
            for depth in range(len(lines["grams"])):
                suffix = head if depth == 0 else add([blocks[0], blocks[2]]+blocks[-2*depth:])
                if 10*energy(suffix) >= 9*energy(full):
                    break
            else:
                raise AssertionError("full suffix")
            for name, g in (("head", head), ("all", keys), ("suffix", suffix)):
                assert 0 < energy(g) < energy(full)
                yield (task, tag, name), depth if name == "suffix" else None, q, full, g, energy(full)-energy(g)


def order(scores):
    keys = [Fraction(a*abs(a), d) for a, d in scores]
    assert len(set(keys)) == 64
    return sorted(IDS, key=keys.__getitem__, reverse=True)


def outcomes(full, proxy, true):
    rank = {i: j for j, i in enumerate(true)}
    inv = sum(rank[i] > rank[j] for i, j in combinations(proxy, 2))
    S, F = set(proxy[:16]), set(true[:16])
    def dot(A, B):
        return sum(full[i][j]*(3 if i in A else -1)*(3 if j in B else -1) for i in IDS for j in IDS)
    x, y, z = dot(S, S), dot(F, F), dot(S, F)
    assert x > 0 and y > 0 and z*z <= x*y
    return inv, len(S & F), z > 0 and 25*z*z >= 16*x*y


def audit_peak(t, a, d, vv, mode, rr):
    """Verify sup <= t < sup+2 by signed squares without taking any roots."""
    def above(k):
        if mode == "free" or (mode == "cap" and a*abs(a) >= vv*d):
            return k*abs(k)*d >= vv*d+max(0, a)**2
        # k sqrt(d+rr) - a >= sqrt(vv rr)
        D = d+rr
        u, v = k*k*D+a*a-vv*rr, -2*a*k
        return k*abs(k)*D >= a*abs(a) and u*abs(u)+v*abs(v)*D >= 0
    assert above(t) and not above(t-2)


def families(lo, hi):
    """Group possible sets by strongest omitted lower key."""
    a = sorted(IDS, key=lo.__getitem__, reverse=True)
    sets = []
    for r in range(17):
        choices = [i for i in a[r+1:] if hi[i] > lo[a[r]]]
        if len(sets)+comb(len(choices), 16-r) > 256:
            return None
        sets.extend(frozenset(a[:r]).union(s) for s in combinations(choices, 16-r))
    assert sets
    return sets


def run(public, reply, checks):
    """Rebuild stopping decisions using just the allowed purchases at each check."""
    p = Pilot(*public)
    at = dict.fromkeys(("rank", "hits", "exact", "decode", "free", "known", "union", "tight", "both"))
    witness = decoded = None
    skips = listed = 0
    for n in checks:
        for i in p.path[len(p.done):n]:
            p.buy(i, reply)
        assert p.done == p.path[:n]
        lo, hi = p.lo, p.hi
        def accept(key):
            if at[key] is None:
                at[key] = n
        if at["rank"] is None and sum(lo[i] < hi[j] for i, j in combinations(p.order, 2)) <= 504:
            accept("rank")
        outside = sorted(hi[i] for i in IDS if i not in p.S)
        for h, target in ((12, "hits"), (16, "exact")):
            if sum(lo[i] > outside[31+h] for i in p.S) >= h:
                accept(target)
        if at["free"] is None:
            fs = families(lo, hi)
            if fs is not None and len(fs) == 1:
                accept("decode")
                decoded = sorted(fs[0])
                strength = p.angle(fs[0])
                if strength:
                    accept("known")
                if strength == 2:
                    accept("free")
            elif at["union"] is not None:
                strength = 0
            elif fs is None:
                skips += 1
                strength = 0
            else:
                listed += len(fs)
                strength = 2
                for f in fs:
                    strength = min(strength, p.angle(f))
                    if not strength:
                        break
            if strength:
                if witness is None:
                    witness = [len(fs), strength]
                accept("tight")
                if strength == 2:
                    accept("union")
        if at["rank"] is not None and at["tight"] is not None:
            accept("both")
    return at, decoded, witness, skips, listed


def decoder(public, reply, pair):
    p = Pilot(*public)
    first = hard = None
    while len(p.done) < 64:
        order = sorted(IDS, key=p.lo.__getitem__, reverse=True)
        i, j = order[15], max(order[16:], key=p.hi.__getitem__)
        if p.lo[i] > p.hi[j]:
            answer = [len(p.done), sorted(order[:16])]
            if first is None:
                first = answer
            if pair or set(order[:16]) <= set(p.done):
                hard = answer
                break
        batch = [k for k in (i, j) if k not in p.done] if pair else [p.direct[len(p.done)]]
        assert batch
        for k in batch:
            p.buy(k, reply)
    if pair:
        final = sorted(IDS, key=p.lo.__getitem__, reverse=True)
        assert p.lo[final[15]] > max(p.hi[j] for j in final[16:])
        return p.done, set(final[:16])
    return first, hard


def price(p, scores, F, rec, hindsight):
    O = set(IDS)-F
    L, H = [[v//64 for v in keys] for keys in (p.lo, p.hi)]
    a, b = [], []
    for m, d in scores:
        k = isqrt(m*m//d)
        assert k*k*d < m*m < (k+1)**2*d
        a.append(k if m > 0 else -k-1)
        b.append(a[-1]+1)

    # Move the box threshold down to the strongest outsider that must be beaten.
    def box(selected, h):
        unselected = set(IDS)-selected
        before = sorted(p.lo[i] for i in selected)
        after = sorted(64*a[i]+63-i for i in selected)
        old = sorted(p.hi[i] for i in unselected)
        new = sorted(64*b[i]+63-i for i in unselected)
        result = 65
        for u in old+new:
            if bisect_right(after, u) <= 16-h and bisect_right(new, u) >= 32+h:
                left = max(0, bisect_right(before, u)-(16-h))
                right = max(0, 32+h-bisect_right(old, u))
                result = min(result, left+right)
        return result
    assert hindsight == dict(decode=box(F, 16), hits=box(p.S, 12), exact=box(p.S, 16))

    def graph(delta, outside, inside):
        need = {i for i in F if L[i]+delta < max(outside[j] for j in O)}
        need |= {j for j in O if H[j]-delta > min(inside[i] for i in F)}
        edges = {(i, j) for i in F-need for j in O-need if L[i]+delta < H[j]-delta}
        return need, edges
    need, edges = graph(2, a, b)
    assert (need, edges) == graph(-1, b, a)
    cert = set(rec["certificate"])
    assert min(a[i] if i in cert else L[i] for i in F) > max(b[i] if i in cert else H[i] for i in O)
    seen = set()
    for i, j in rec["pack"]:
        part = {i, j}-{None}
        assert (i is None or i in F) and (j is None or j in O)
        assert part and not part & seen
        assert ((i, j) in edges if len(part) == 2 else part <= need)
        seen.update(part)
    assert len(rec["pack"]) == rec["optimal"] == len(cert)
    def weight(V):
        return sum(1+i%7 for i in V)
    def minimum(E):
        if not E:
            return 0
        i = min(E)[0]
        neighbors = {v for u, v in E if u == i}
        return min(weight([i])+minimum({e for e in E if e[0] != i}),
                   weight(neighbors)+minimum({e for e in E if e[1] not in neighbors}))
    assert rec["weighted"] == weight(need)+minimum(edges)
    return len(need)


def audit(key, q, full, g, vv, row, mode, rec):
    radii = [full[i][i]-g[i][i] for i in IDS]
    assert min(radii) > 0
    trial = row["trials"][mode]
    fails = sum(radii[i] > g[i][i] for i in IDS)
    if mode == "cap" and fails:
        assert trial == {"violations": fails} and rec is None
        if key[2] != "head":
            print(*key, "invalid cap rows", fails)
        return None
    visible = [(sum(g[i][j] for j in q), g[i][i]) for i in IDS]
    public = [r[:64] for r in g[:64]], visible, vv, mode, radii if mode == "fixed" else None
    def trace(policy, option):
        bought = []
        def reply(i, previous):
            assert i not in bought and tuple(bought) == previous
            bought.append(i)
            return sum(full[i][j] for j in q), radii[i], [full[i][j]-g[i][j] for j in previous]
        return policy(public, reply, option)
    p = Pilot(*public)
    for i, (a, d) in enumerate(visible):
        assert p.lo[i]%64 == p.hi[i]%64 == 63-i
        assert p.rr[i] == {"cap": d, "fixed": radii[i], "free": None}[mode]
        audit_peak(p.hi[i]//64, a, d, vv, mode, p.rr[i])
        audit_peak(-(p.lo[i]//64), -a, d, vv, mode, p.rr[i])
    assert p.order == order(visible) and p.S == set(p.order[:16])
    assert trial["direct_path"] == p.direct == sorted(IDS, key=lambda i: -p.hi[i])
    assert trial["path"] == p.path == sorted(IDS, key=lambda i: (i not in p.order[:16], -p.hi[i]))
    when, decoded, proof, skips, listed = trace(run, ALL)
    grid = trace(run, GRID)[0]
    soft, hard = trace(decoder, False)
    path, result = trace(decoder, True)
    assert (when, decoded, proof) == (trial["when"], trial["decoded"], trial["witness"]), key
    assert (skips, listed) == (trial["work"]["overflows"], trial["work"]["sets"])
    assert (soft, hard) == (trial["soft"], trial["hard"])
    assert path == rec["path"] and len(set(path)) == len(path) == rec["paid"]
    scores = [(sum(full[i][j] for j in q), full[i][i]) for i in IDS]
    true = order(scores)
    F = set(true[:16])
    assert result == F and (decoded is None or decoded == sorted(F))
    assert all(z is None or z[1] == sorted(F) for z in (soft, hard))
    inv, hits, good = outcomes(full, p.order, true)
    assert (inv, hits, good) == (row["discord"], row["hits"], row["passed"])
    assert inv <= 504 or when["rank"] is None
    assert hits >= 12 or when["hits"] is None
    assert hits == 16 or when["exact"] is None
    assert good or when["tight"] is None
    for target in ("tight", "both"):
        stop = when[target]
        assert grid[target] == (None if stop is None else next(n for n in GRID if n >= stop))
    costs = {k: v if v is not None else 64 for k, v in when.items()}
    costs["soft"] = 64 if soft is None else soft[0]
    for target in ("tight", "both"):
        costs["grid_"+target] = 64 if grid[target] is None else grid[target]
    mandatory = price(p, scores, F, rec, trial["hindsight"])
    assert trial["hindsight"]["decode"] == rec["optimal"] <= len(path) <= 2*rec["optimal"]
    assert costs["soft"] == rec["direct"] and costs["tight"] == rec["direction"]
    if proof is not None and (proof[1] == 1 or not costs["tight"]):
        print(*key, mode, "direction, witness, joint", costs["tight"], proof, costs["both"])
    if key[1:] == ("single", "all") and mode == "fixed" and key[0] in ("70-wiki1", "70-bool", "160-extract"):
        print(key[0], "direction, witness, decode, mandatory, optimum, pair", costs["tight"], proof,
              costs["decode"], mandatory, rec["optimal"], len(path))
        if key[0] == "70-bool":
            print("Pack, certificate and committed pair path", rec["pack"], rec["certificate"], path)
        if key[0] == "70-wiki1":
            print("Lost and gained IDs, joint cost", sorted(p.S-F), sorted(F-p.S), costs["both"])
    if key[1:] == ("single", "all") and mode == "free" and good:
        def signed_score(i):
            m, d = scores[i]
            return Fraction(m*abs(m), d)
        if -vv < signed_score(true[16]) < signed_score(true[15]) < vv:
            assert costs["tight"] == 64
        else:
            print(key[0], "outside the unrestricted obstruction, saving", 64-costs["tight"])
    return costs | dict(best=rec["optimal"], pair=len(path), good=good)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    def table(name, cols, size):
        data = json.loads((X / name).read_bytes())
        index = {tuple(r[c] for c in cols): r for r in data}
        assert len(data) == len(index) == size
        return index
    cols = ("task", "tag", "name")
    attempts = table("gate/attempts.json", cols, 192)
    prices = table("set-price/witnesses.json", cols+("mode",), 504)
    groups = defaultdict(list)
    work = Counter()
    for key, depth, q, full, g, vv in panels():
        row = attempts.pop(key)
        assert row["depth"] == depth and set(row["trials"]) == {"free", "cap", "fixed"}
        for mode, trial in row["trials"].items():
            costs = audit(key, q, full, g, vv, row, mode, prices.pop(key+(mode,), None))
            group = groups[key[1:]+(mode,)]
            if costs is not None:
                group.append(costs)
                work.update(trial["work"])
    assert not attempts and not prices
    print("Shared-path counters", sorted(work.items()))
    print("Eligible, passing | releases/savings for rank hits direct known direction joint | grid direction joint | paid best pair direct direction | earlier equal later")
    for key, group in sorted(groups.items(), reverse=True):
        def summary(k):
            return f"{sum(r[k]<64 for r in group)}/{sum(64-r[k] for r in group)}"
        def paid(k):
            return 2048-sum(64-r[k] for r in group)
        diff = [r["tight"]-r["best"] for r in group]
        print(*key, len(group), sum(r["good"] for r in group), "|",
              *(summary(k) for k in ("rank", "hits", "soft", "known", "tight", "both")), "|",
              2048-paid("grid_tight"), 2048-paid("grid_both"), "|",
              *(paid(k) for k in ("best", "pair", "soft", "tight")), "|",
              sum(d<0 for d in diff), diff.count(0), sum(d>0 for d in diff))
    g = groups["single", "all", "fixed"]
    print("First key lines with lengths, releases through checkpoints", *(sum(r["tight"]<=j for r in g) for j in GRID))
    print("Saving with cap at 32", sum(64-r["tight"] for r in g if r["tight"]<=32))
    print("Before upper order", sum(r["tight"]<r["soft"] for r in g))


if __name__ == "__main__":
    main()
