"""Retained dyadic panels only. Rebuild words, keys, stops and work."""
from collections import Counter
from fractions import Fraction
import gzip
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, isqrt
from pathlib import Path
import sys

X = Path(__file__).resolve().parents[2]
A = X / "angle-bits"
sys.path.insert(0, str(A))
import replay_words as original
from angles import free_test, refine
from positive import positive

IDS = range(64)
WIDTHS = (0, 1, 2, 3, 4, 6, "exact")
GRID = (0, 16, 24, 32, 40, 48, 56, 60, 62, 63, 64)
TARGETS = ("rank", "hits", "exact", "decode", "soft", "pair", "tight", "both")
UNIT = 1 << 192
B = 1 << 224


def cosine(i):
    """Bracket cos(i*pi/128) by bisection and exact double angles."""
    if i in (0, 64):
        return (B, B) if i == 0 else (0, 0)
    def compare(i, a, b):
        if i == 0 or i == 64:
            return (b if i == 0 else 0)-a
        if a <= 0:
            return 1
        # cos and the trial are positive, so squaring preserves order.
        a, b = 2*a*a-b*b, b*b
        if i <= 32:
            return compare(2*i, a, b)
        return -compare(128-2*i, -a, b)
    lo, hi = 0, B
    while hi-lo > 1:
        k = (lo+hi)//2
        if compare(i, k, B) >= 0:
            lo = k
        else:
            hi = k
    assert compare(i, lo, B) >= 0 >= compare(i, hi, B)
    return lo, hi


C = [cosine(i) for i in range(65)]


def word(d, r):
    assert d > 0 and r >= 0
    if r == d:
        return 32
    target = d*B*B
    j = sum((d+r)*c*c > target for c, _ in C[1:-1])
    assert (d+r)*C[j][0]**2 >= target > (d+r)*C[j+1][1]**2
    return j


def root(n, d=1):
    a = isqrt(n*B*B//d)
    return a, a+int(a*a*d < n*B*B)


def roof(n):
    return isqrt(n)+int(isqrt(n)**2 < n)


def bounds(a, d, v, width, code):
    """Certify actual endpoint ceilings and switched length ceilings."""
    if width == "exact":
        endpoints = [(root(d, d+code), root(code, d+code))]
        radius = roof(code)
    else:
        step = 64 >> width
        left, right = code*step, (code+1)*step
        endpoints = [(C[j], C[64-j]) for j in (left, right)]
        radius = None
        if right < 64:
            l, h = C[right]
            radius = isqrt(d*(B*B-l*l)//(l*l))+1
            assert (radius-1)**2*h*h < d*(B*B-h*h)
            assert d*(B*B-l*l) <= radius**2*l*l

    def upper(a):
        p, q = root(a*a, d)
        if a < 0:
            p, q = -q, -p
        x, y = root(v)
        values = [(min(p*c, p*e)+x*s, max(q*c, q*e)+y*t)
                  for (c, e), (s, t) in endpoints]
        if a > 0 and width != "exact":
            # The free peak has squared cosine a^2/(a^2+vd).
            z, target = a*a+v*d, a*a*B*B
            if C[left][0]**2*z > target > C[right][1]**2*z:
                values.append(tuple(h*B for h in root(z, d)))
            else:
                assert C[left][1]**2*z < target or target < C[right][0]**2*z
        low, high = map(max, zip(*values))
        tick = -(-high//(B*B))
        assert (tick-1)*B*B < low <= high <= tick*B*B
        return tick
    return -upper(-a), upper(a), radius


def banks():
    for key, i, loss in product(("challenge", "easy", "hellaswag", "openbook"),
                                range(8), ("letter", "text")):
        task = f"{key}{i}-{loss}"
        yield "primary", task, 6, "grams/"+task
    for model, L in (("70", 6), ("160", 12)):
        for key, i in product(("common", "quartz", "wiki", "program"), range(4)):
            task = f"{model}-{key}{i}"
            yield "paired" if i else "extra", task, L, "transfer/"+task
        for key in ("bool", "math", "extract", "same"):
            task = model+"-"+key
            yield "paired", task, L, "fresh/"+task+"-reference-reference"


def read(name):
    return json.loads(gzip.decompress((X / "selection" / (name+".json.gz")).read_bytes()))


def matrix(values):
    g = [[0]*68 for _ in range(68)]
    for (i, j), x in zip(combinations_with_replacement(range(68), 2), values, strict=True):
        a, b = x.as_integer_ratio()
        assert UNIT % b == 0
        g[i][j] = g[j][i] = a*(UNIT//b)
    return g


def add(*grams):
    return [list(map(sum, zip(*rows))) for rows in zip(*grams)]


def energy(g, q):
    return sum(g[i][j] for i in q for j in q)


def panels(totals):
    for group, task, L, source in banks():
        raw = read(source)
        if group == "primary":
            assert task == raw["key"]+"-"+raw["loss"]
        else:
            assert task == raw["model"]+"-"+raw["key"]
        assert raw["ids"] == list(range(68))
        assert raw["groups"] == ["head", "embedding", "final"]+[
            name+str(i) for i in range(L) for name in ("attn", "mlp")]
        blocks = list(map(matrix, raw["grams"]))
        assert len(blocks) == 3+2*L
        full = add(*blocks)
        components = blocks.copy()
        projections = {0: blocks[0]}
        for d in range(1, L):
            projections[d] = add(blocks[0], blocks[2], *blocks[-2*d:])
        if group == "paired":
            key = read("depth/"+task)
            assert key["tag"]+"-"+key["task"] == task and key["names"][0] == "key"
            lines = [matrix(layer[0]) for layer in key["grams"]]
            assert len(lines) == L
            projections[None] = add(blocks[0], *lines)
            for j, line in enumerate(lines):
                attn = blocks[3+2*j]
                components[3+2*j] = [[x-y for x, y in zip(a, b)] for a, b in zip(attn, line)]
            components.extend(lines)
        for g in components:
            positive(g)
        totals["components"] += len(components)
        words = {d: [word(g[i][i], full[i][i]-g[i][i]) for i in IDS]
                 for d, g in projections.items()}
        totals["fields"] += len(words)*64
        for tag, q in (("single", range(64, 65)), ("average", range(64, 68))):
            depth = next(d for d in range(L) if 10*energy(projections[d], q) >= 9*energy(full, q))
            for d in ([depth, None] if group == "paired" else [depth]):
                name = "all" if d is None else "suffix"
                yield (group, task, tag, name), L, d, q, full, projections[d], words[d]


def scores(g, q):
    return [(sum(g[i][j] for j in q), g[i][i]) for i in IDS]


def ordered(scores):
    values = [Fraction(a*abs(a), d) for a, d in scores]
    assert len(set(values)) == 64
    return sorted(IDS, key=values.__getitem__, reverse=True)


def verify_truth(g, q, proxy, row):
    true = ordered(scores(g, q))
    r = {i: k for k, i in enumerate(true)}
    inv = sum(r[i] > r[j] for i, j in combinations(proxy, 2))
    s, f = set(proxy[:16]), set(true[:16])
    def dot(a, b):
        return sum((3 if i in a else -1)*(3 if j in b else -1)*g[i][j]
                   for i in IDS for j in IDS)
    x, y, z = dot(s, s), dot(f, f), dot(s, f)
    assert x > 0 and y > 0 and z*z <= x*y
    assert (inv, len(s & f), z > 0 and 25*z*z >= 16*x*y) == (
        row["discord"], row["hits"], row["passed"])
    return f


def oracle(full, g, q):
    """One fresh purchase history per policy, with no cross-route credit."""
    paid = []
    def reveal(i, prior):
        assert i in IDS and i not in paid and list(prior) == paid
        paid.append(i)
        return (sum(full[i][j] for j in q), full[i][i]-g[i][i],
                [full[i][j]-g[i][j] for j in prior])
    return reveal


def sets(order, lo, hi):
    # The strongest omitted lower key has rank 1 through 17.
    out = []
    for k in range(17):
        allowed = [i for i in order[k+1:] if hi[i] > lo[order[k]]]
        if len(out)+comb(len(allowed), 16-k) > 256:
            return []
        out.extend(frozenset(order[:k]).union(f) for f in combinations(allowed, 16-k))
    return out


def directions(g, s, caps, fixed, hidden):
    """Rebuild Gram contractions, then use the reviewed scalar searches."""
    row = [sum(r) for r in g]
    total = sum(row)
    def dot(a, b):
        ab = sum(g[i][j] for i in a for j in b)
        return total-4*(sum(row[i] for i in a)+sum(row[j] for j in b))+16*ab
    xx = dot(s, s)
    assert xx > 0
    def check(f, unpaid):
        if s == f:
            return 2
        switched = s ^ f
        if any(caps[i] is None for i in switched & unpaid):
            return 0
        w = sum(caps[i] for i in switched & unpaid)
        known = switched-unpaid
        hd = sum((16 if (i in s) == (j in s) else -16)*hidden[i][j]
                 for i in known for j in known)
        vis = xx, dot(f, f), dot(s, f)
        assert vis[1] > 0
        if free_test(*vis, hd, w):
            return 2
        if len(unpaid) == 64 or any(caps[i] is None for i in unpaid):
            return 0
        paid = set(IDS)-unpaid
        assert s <= paid
        common = unpaid-f
        upper = sum(caps[i] for i in common)
        lower = max([0]+[isqrt(fixed[i])-(upper-caps[i]) for i in common]) if fixed else 0
        def partial(a, b):
            return sum((3 if i in a else -1)*(3 if j in b else -1)*hidden[i][j]
                       for i in paid for j in paid)
        hid = partial(s, s), partial(f, f), partial(s, f)
        assert hid[0]+hid[1]-2*hid[2] == hd
        return int(refine(vis, hid, lower, upper, w))
    return check


def simulate(gram, proxy, boxes, fixed, replies):
    """Use only the chosen metadata, visible Gram and purchased replies."""
    s = frozenset(proxy[:16])
    lower = [(x, -i) for i, (x, y, c) in enumerate(boxes)]
    upper = [(y, -i) for i, (x, y, c) in enumerate(boxes)]
    direct = sorted(IDS, key=upper.__getitem__, reverse=True)
    path = [i for i in direct if i in s]+[i for i in direct if i not in s]
    at, answers, witness = {}, [], None
    skips = listed = 0
    for route, reply in zip(("gate", "direct", "pair"), replies, strict=True):
        lo, hi, bought = lower.copy(), upper.copy(), []
        hidden = [[None]*64 for _ in IDS]
        angle = directions(gram, s, [c for x, y, c in boxes], fixed, hidden)
        while len(bought) < 64:
            n = len(bought)
            a = sorted(IDS, key=lo.__getitem__, reverse=True)
            i, j = a[15], max(a[16:], key=hi.__getitem__)
            decoded = lo[i] > hi[j]
            f, unpaid = frozenset(a[:16]), set(IDS)-set(bought)
            if route == "gate":
                batch = [path[n]]
                if n == 0 or n >= 16:
                    if "rank" not in at and sum(lo[i] < hi[j] for i, j in combinations(proxy, 2)) <= 504:
                        at["rank"] = n
                    cut = sorted(hi[i] for i in IDS if i not in s)[43]
                    if sum(lo[i] > cut for i in s) >= 12:
                        at.setdefault("hits", n)
                    if decoded:
                        if "decode" not in at:
                            answers.append(f)
                        at.setdefault("decode", n)
                        if f == s:
                            at.setdefault("exact", n)
                    if (decoded and "free" not in at) or "union" not in at:
                        choices = [f] if decoded else sets(a, lo, hi)
                        if not decoded:
                            skips += not choices
                            listed += len(choices)
                        strength = 2 if choices else 0
                        for choice in choices:
                            strength = min(strength, angle(choice, unpaid))
                            if not strength:
                                break
                        if strength:
                            if witness is None:
                                witness = [len(choices), strength]
                            at.setdefault("tight", n)
                            if decoded:
                                at.setdefault("known", n)
                            if strength == 2:
                                at.setdefault("union", n)
                                if decoded:
                                    at.setdefault("free", n)
            elif route == "direct":
                if decoded:
                    if "soft" not in at:
                        answers.append(f)
                    at.setdefault("soft", n)
                    if not f & unpaid:
                        at["hard"] = n
                        answers.append(f)
                        break
                batch = [direct[n]]
            else:
                if decoded:
                    answers.append(f)
                    break
                batch = [k for k in (i, j) if k in unpaid]
                assert batch
            for k in batch:
                m, r, dots = reply(k, tuple(bought))
                hidden[k][k] = r
                for h, x in zip(bought, dots, strict=True):
                    hidden[k][h] = hidden[h][k] = x
                d = gram[k][k]+r
                t = isqrt(m*m//d)
                u = t+int(t*t*d != m*m)
                x, y = (t, u) if m >= 0 else (-u, -t)
                assert lo[k] <= (x, -k) <= (y, -k) <= hi[k]
                lo[k], hi[k] = (x, -k), (y, -k)
                bought.append(k)
        if len(bought) == 64:
            a = sorted(IDS, key=lo.__getitem__, reverse=True)
            assert all(lo[i][0] > hi[j][0] for i, j in zip(a, a[1:]))
            answers.append(set(a[:16]))
    at["pair"] = len(bought)
    at["both"] = max(at.get("rank", 64), at.get("tight", 64))
    costs = {t: at.get(t, 64) for t in TARGETS+("hard",)}
    result = dict(path=path, direct=direct, pair=bought, witness=witness, costs=costs)
    return result, answers, at, (skips, listed)


def example(gram, proxy, boxes):
    """Direct scale-one test of every surviving set before any purchase."""
    s = frozenset(proxy[:16])
    lo = [(x, -i) for i, (x, y, c) in enumerate(boxes)]
    hi = [(y, -i) for i, (x, y, c) in enumerate(boxes)]
    choices = sets(sorted(IDS, key=lo.__getitem__, reverse=True), lo, hi)
    assert Counter(len(s-f) for f in choices) == {0: 1, 1: 41, 2: 93, 3: 23}
    def dot(a, b):
        return sum((3 if i in a else -1)*(3 if j in b else -1)*gram[i][j]
                   for i in IDS for j in IDS)
    x = dot(s, s)
    for f in choices:
        w = sum(boxes[i][2] for i in s ^ f)
        margin = 10*dot(s, f)-4*(x+dot(f, f))-72*w*w
        assert 100*margin > 127*x > 0
    print("challenge7-letter first query at zero, sets passing at scale one", len(choices))


def audit(key, L, depth, q, full, g, words, row, totals):
    assert L == row["layers"] and depth == row["depth"]
    assert set(row["trials"]) == set(map(str, WIDTHS))
    gram = [r[:64] for r in g[:64]]
    visible = scores(g, q)
    proxy = ordered(visible)
    v = energy(full, q)-energy(g, q)
    assert v > 0 and energy(g, q) > 0
    decisions, answers = [], []
    for w in WIDTHS:
        fixed = [full[i][i]-g[i][i] for i in IDS] if w == "exact" else None
        payload = None if fixed else [j >> (6-w) for j in words]
        codes = fixed or payload
        boxes = [bounds(a, d, v, w, codes[i]) for i, (a, d) in enumerate(visible)]
        p = (original.Pilot(gram, visible, v, "fixed", fixed) if fixed else
             original.encoder.Bins(gram, visible, v, w, payload))
        for i, (x, y, radius) in enumerate(boxes):
            assert (p.lo[i], p.hi[i]) == (64*x+63-i, 64*y+63-i)
            assert radius == (None if p.rr[i] is None else roof(p.rr[i]))
        replies = [oracle(full, g, q) for _ in range(3)]
        observed, sets_found, at, work = simulate(gram, proxy, boxes, fixed, replies)
        assert observed | {"payload": payload} == row["trials"][str(w)], (key, w)
        replay = p.run(oracle(full, g, q))
        assert all(at.get(k, 64) == (64 if j is None else j) for k, j in replay["when"].items())
        assert work == (replay["work"]["overflows"], replay["work"]["sets"])
        if key[1:3] == ("challenge7-letter", "single") and w == 3:
            example(gram, proxy, boxes)
            assert [at[k] for k in ("tight", "pair", "decode", "rank")] == [0, 8, 18, 36]
            assert row["hits"] == 15
        totals.update(replay["work"])
        decisions.append(at)
        answers.extend(sets_found)
    truth = verify_truth(full, q, proxy, row)
    assert all(f == truth for f in answers)
    for at in decisions:
        assert at.get("rank", 64) == 64 or row["discord"] <= 504
        assert at.get("hits", 64) == 64 or row["hits"] >= 12
        assert at.get("exact", 64) == 64 or row["hits"] == 16
        assert row["passed"] or all(at.get(k, 64) == 64 for k in ("free", "known", "union", "tight", "both"))


def price(r, t="tight", w=3):
    return r["trials"][str(w)]["costs"][t]


def visits(rows, t):
    direct = projected = extra = resumed = 0
    for r in rows:
        L, d, j = r["layers"], r["depth"], price(r, t)
        if d is None:
            d = L
        direct += 64*L
        projected += 64*d
        extra += j*L
        resumed += (64-j)*d+j*L
    return [direct, projected, extra, projected+extra, resumed]


def reuse(bank):
    """First query then mean. Retain purchased gradients, preserve both paths."""
    totals = Counter()
    for a in bank:
        if a["tag"] != "single":
            continue
        b, = [r for r in bank if r["task"] == a["task"] and r["tag"] == "average"]
        L = a["layers"]
        totals.update(setup=64*L, direct=128*L, direct_with_slots=(128-price(a))*L)
        cache = set()
        for r in (a, b):
            d = L if r["depth"] is None else r["depth"]
            purchased = set(r["trials"]["3"]["path"][:price(r)])
            extra, unseen = len(purchased-cache), 64-len(cache)
            totals.update(restart=64*d+price(r)*L, resume=64*d+price(r)*(L-d),
                          keep_restart=unseen*d+extra*L, keep_resume=unseen*d+extra*(L-d))
            cache |= purchased
    for k in ("restart", "resume", "keep_restart", "keep_resume"):
        totals[k] += totals["setup"]
    print("Both queries including separate setup", sorted(totals.items()))


def report(rows):
    lines = iter((A/"counts.txt").read_text().splitlines())
    tables = {}
    for line in (A/"README.md").read_text().splitlines():
        if line.startswith(("| Primary", "| Extra", "| Paired")):
            label, *values = [v.strip() for v in line.split("|")[1:-1]]
            tables[label, len(values)] = [int(v.replace(",", "")) for v in values]
    routes = ("tight", "both", "pair")
    for group, name in (("primary", "suffix"), ("extra", "suffix"), ("paired", "suffix"), ("paired", "all")):
        bank = [r for r in rows if r["group"] == group and r["name"] == name]
        label = group.title()+(" suffix" if name == "suffix" else " key lines")
        for tag, suffix in (("single", ", first"), ("average", ", mean")):
            part = [r for r in bank if r["tag"] == tag]
            n, good = len(part), sum(r["passed"] for r in part)
            assert all(r["discord"] <= 504 for r in part)
            assert next(lines) == f"{group} {name} {tag} {n} rank {n} direction {good}"
            assert next(lines).startswith("bits.") and next(lines).startswith("then direction.")
            def saved(t, w):
                paid = [price(r, t, w) for r in part]
                return f"{n-paid.count(64)}/{64*n-sum(paid)}"
            for w in WIDTHS:
                stops = [price(r, w=w) for r in part]
                grid = sum(64-min(k for k in GRID if k >= j) for j in stops)
                earlier = [sum(j < price(r, t, w) for j, r in zip(stops, part)) for t in ("decode", "pair")]
                detail = [stops.count(0), sum(j <= 32 for j in stops), *earlier, grid]
                assert next(lines).split() == [str(w), *(saved(t, w) for t in TARGETS), "|", *map(str, detail)]
                if w == 3:
                    entry = [n, good, n-stops.count(64), *detail[1:3],
                             *(sum(price(r, t) for r in part) for t in ("tight", "pair", "both"))]
                    assert tables.pop((label+suffix, 8)) == entry
                    print(group, name, tag, "good, zero, before pair, saved on grid", good, detail[0], detail[3], grid)
            assert next(lines).startswith("3 bits. blocks")
            for t in routes:
                assert next(lines).split() == [t, *map(str, visits(part, t))]
            if tag == "single":
                assert tables.pop((label, 5)) == visits(part, "tight")
                assert tables.pop((label, 8)) == [64*n]+[sum(64-price(r, w=w) for r in part) for w in WIDTHS]
        assert next(lines).startswith("3 bits. both queries")
        for t in routes:
            paid = []
            for r in bank:
                j = price(r, t)
                order = r["trials"]["3"]["pair" if t == "pair" else "path"]
                paid.extend((r["task"], i) for i in (IDS if j == 64 else order[:j]))
            assert len(paid) == sum(price(r, t) for r in bank)
            assert next(lines).split() == [t, str(len(paid)), str(len(set(paid))), str(64*n)]
        for t in routes:
            rises = sum(price(r, t, b) > price(r, t, a) for r in bank for a, b in zip(WIDTHS, WIDTHS[1:]))
            assert next(lines) == f"increases with added information {t} {rises}"
        reuse(bank)
    assert not tables and next(lines, None) is None
    for w in WIDTHS:
        misses = sum(price(r, w=w) == 64 and r["passed"] for r in rows)
        print(w, "good directions refused", misses)
    for r in rows:
        if not r["passed"]:
            print("Failed direction", r["name"], r["tag"], r["task"], "hits", r["hits"])
        if r["task"] == "challenge5-text" and r["tag"] == "single":
            assert (price(r), price(r, w=4)) == (28, 30)
            assert r["trials"]["3"]["path"][:28] != r["trials"]["4"]["path"][:28]


def unresolved_pair():
    """A tie and a strict order can both leave two paid endpoints unresolved."""
    m = 1 << 32
    gram = [[(1+(i == j))*m for j in IDS] for i in IDS]
    for t in (0, 1):
        visible = [(2*m+i*t, 2*m) for i in IDS]
        assert word(2*m, m+t) >> 3 == 3
        assert all(113511**2*(3*m+t) < (3*m+i*t)**2 < 113512**2*(3*m+t) for i in IDS)
        def reply(i, prior):
            return 3*m+i*t, m+t, [m]*len(prior)
        for p in (original.encoder.Bins(gram, visible, m, 3, [3]*64),
                  original.Pilot(gram, visible, m, "fixed", [m+t]*64)):
            assert p.S == (set(range(48, 64)) if t else set(range(16)))
            try:
                original.pair_path(p, reply)
            except AssertionError as exc:
                assert exc.__traceback__.tb_next.tb_frame.f_code is original.pair_path.__code__
                order = sorted(IDS, key=p.lo.__getitem__, reverse=True)
                i, j = order[15], max(order[16:], key=p.hi.__getitem__)
                assert len(p.done) == 17 and (i, j) == (15, 16)
                assert {i, j} <= set(p.done) and p.lo[i] < p.hi[j]
            else:
                raise AssertionError("Expected an unresolved pair")
    print("Four synthetic pair-decoder stops after 17 purchases")


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    rows = json.loads((A/"outcomes.json").read_bytes())
    index = {(r["group"], r["task"], r["tag"], r["name"]): r for r in rows}
    assert len(rows) == len(index) == 272
    totals = Counter()
    for request in panels(totals):
        audit(*request, index.pop(request[0]), totals)
    assert not index
    print("Requests, trials, candidate intervals", len(rows), 7*len(rows), 7*64*len(rows))
    print("Components, fields and original shared-path counters", sorted(totals.items()))
    report(rows)
    unresolved_pair()


if __name__ == "__main__":
    main()
