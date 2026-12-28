"""Independent replay from packed Grams. No imports from the sweep."""
from decimal import Decimal, getcontext
from fractions import Fraction
import gzip
from itertools import combinations
import json
from math import comb, gcd
from pathlib import Path

X = Path(__file__).resolve().parents[2]
S = X / "scales"
BITS = 72
D = 2**BITS
IDS = range(64)
getcontext().prec = 70


def product(a, b):
    return [sum(a[i]*b[k-i] for i in range(len(a)) if 0 <= k-i < len(b))
            for k in range(len(a)+len(b)-1)]


def primitive(a):
    while a and not a[-1]:
        a.pop()
    if a:
        divisor = gcd(*a)
        return [v//divisor for v in a]
    return []


def remainder(a, b):
    # Integer elimination with positive scaling to preserve Sturm signs.
    a = a.copy()
    while len(a) >= len(b):
        gap = len(a)-len(b)
        lead = a[-1] if b[-1] > 0 else -a[-1]
        a = [v*abs(b[-1]) for v in a]
        for j, w in enumerate(b):
            a[gap+j] -= lead*w
        while a and not a[-1]:
            a.pop()
    return primitive([-v for v in a])


def evaluate(poly, x):
    result = 0
    for v in poly:
        result = result*x+v
    return result


def roots(c):
    # Convert y=r^2 to ordinary x powers, x=y/(1+y). Work on [0,1].
    n = len(c)-1
    p = primitive([sum(c[k]*comb(n-k, j-k)*(-1)**(j-k) for k in range(j+1))
                   for j in range(n+1)])
    assert p and p[0] and sum(p)
    if len(p) == 1:
        return
    seq = [p, primitive([k*p[k] for k in range(1, len(p))])]
    while len(seq[-1]) > 1:
        q = remainder(*seq[-2:])
        if not q:
            break
        seq.append(q)
    chain = [[v << (BITS*j) for j, v in enumerate(reversed(f))] for f in seq]

    def variations(x):
        signs = [v > 0 for f in chain if (v := evaluate(f, x))]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    def isolate(lo, hi, u, v):
        assert u >= v
        if u == v:
            return
        if u-v > 1:
            assert hi > lo+1
            mid = (lo+hi)//2
            assert evaluate(chain[0], mid)
            w = variations(mid)
            yield from isolate(lo, mid, u, w)
            yield from isolate(mid, hi, w, v)
            return
        sign = evaluate(chain[0], lo) > 0
        assert sign != (evaluate(chain[0], hi) > 0)
        while hi-lo > 1:
            mid = (lo+hi)//2
            val = evaluate(chain[0], mid)
            assert val
            if (val > 0) == sign:
                lo = mid
            else:
                hi = mid
        yield lo, sign

    yield from isolate(0, D, variations(0), variations(D))


def positive(c, a):
    # Enclose the dot on the closed grid cell using monotone monomials.
    b = D-a
    terms = zip(c, ((b-1)**2, a*(b-1), a*a), (b*b, (a+1)*b, (a+1)**2))
    lo = hi = 0
    for v, x, y in terms:
        lo += min(v*x, v*y)
        hi += max(v*x, v*y)
    assert lo > 0 or hi < 0
    return lo > 0


def index(i, j):
    if i > j:
        i, j = j, i
    return (135-i)*i//2+j


def load(task):
    def read(folder, suffix=""):
        path = X / "selection" / folder / (task+suffix+".json.gz")
        return json.loads(gzip.decompress(path.read_bytes()))["grams"]

    ref = read("transfer") if task[-1].isdigit() else read("fresh", "-reference-reference")
    layers = [(k, q) for k, _, q in read("depth")]
    rows = ref + [g for pair in layers for g in pair]
    scale = max(v.as_integer_ratio()[1] for row in rows for v in row)

    def fixed(row):
        return [a*(scale//b) for a, b in (v.as_integer_ratio() for v in row)]

    whole = list(map(sum, zip(*map(fixed, ref))))
    layers = [(fixed(k), fixed(q)) for k, q in layers]
    key, query = [list(map(sum, zip(*group))) for group in zip(*layers)]
    rest = [v-k-q for v, k, q in zip(whole, key, query)]
    return fixed(ref[0]), (key, rest, query), layers


def score(g, validation, i):
    return sum(g[index(i, j)] for j in validation), g[index(i, i)]


def order(g, validation):
    def key(i):
        d, s = score(g, validation, i)
        assert s > 0
        return d/s.sqrt() if isinstance(s, Decimal) else Fraction(d*abs(d), s)
    keys = list(map(key, IDS))
    assert len(set(keys)) == 64
    return sorted(IDS, key=keys.__getitem__, reverse=True)


def crossings(mats, validation):
    dots, lengths = zip(*(zip(*(score(g, validation, i) for g in mats)) for i in IDS))
    squared = [product(d, d) for d in dots]
    swaps = {}
    discarded = 0
    for i, j in combinations(IDS, 2):
        poly = [u-v for u, v in zip(product(squared[i], lengths[j]), product(squared[j], lengths[i]))]
        for a, left_positive in roots(poly):
            sign = positive(dots[i], a)
            if sign != positive(dots[j], a):
                discarded += 1
            else:
                assert a not in swaps
                swaps[a] = (i, j) if sign == left_positive else (j, i)
    return swaps, discarded


def forms(g, first, second):
    # Expand centering against row sums and the grand total.
    totals = [sum(g[index(i, j)] for j in IDS) for i in IDS]
    raw, centered = [], []
    for s, t in ((first, first), (second, second), (first, second)):
        u = sum(g[index(i, j)] for i in s for j in t)
        raw.append(u)
        centered.append(16*u-4*sum(totals[i] for i in (*s, *t))+sum(totals))
    return centered, raw


def rank_bits(errors, hits):
    return f"{int(errors <= 504)}{int(hits >= 12)}{int(hits == 16)}"


def discordances(head, full):
    pos = {v: j for j, v in enumerate(head)}
    return {tuple(sorted((i, j))) for i, j in combinations(full, 2) if pos[i] > pos[j]}


def value(triple, a):
    k, b, q = triple
    return ((D-a)*k+a*b)*(D-a)+a*a*q


def path(mats, head, validation, row):
    swaps, discarded = crossings(mats, validation)
    assert (len(swaps), discarded) == (row["swaps"], row["opposite_sign"])
    full = order(mats[0], validation)
    errors = discordances(head, full)
    first = set(head[:16])
    assert head[:16] == row["first"]
    times, spans = {}, []
    previous = None
    for a in [-1]+sorted(swaps):
        side = cause = None
        if a >= 0:
            u, v = swaps[a]
            i = full.index(u)
            assert full[i+1] == v
            full[i:i+2] = [v, u]
            pair = tuple(sorted((u, v)))
            errors.symmetric_difference_update([pair])
            side = "L" if u < v else "R"
            cause = "%d=%d" % pair
        mask = frozenset(full[:16])
        times[a] = (rank_bits(len(errors), len(first & mask)), mask, side, cause)
        if mask != previous:
            spans.append(a)
            previous = mask
    assert full == order(mats[2], validation) and errors == discordances(head, full)
    assert len(spans)-1 == row["changes"]

    angles = {}
    for lo, hi in zip(spans, spans[1:]+[D]):
        mask = times[lo][1]
        if mask not in angles:
            angles[mask] = [list(zip(*triples)) for triples in
                            zip(*(forms(g, first, mask) for g in mats))]
        for name, (x, y, z) in zip(("centered", "raw"), angles[mask]):
            assert min(x+y) > 0
            poly = [25*u-16*v for u, v in zip(product(z, z), product(x, y))]
            for a, left_positive in roots(poly):
                if lo <= a <= hi and positive(z, a):
                    assert a not in times
                    times[a] = (None, None, "L" if left_positive else "R", name)
    assert len(angles) == row["masks"]
    # Evaluate both angles anew at the right edge of every root bracket.
    events = []
    for a, (rank, mask, side, cause) in sorted(times.items()):
        if rank:
            current, polynomials = rank, angles[mask]
        bits = current
        for triple in polynomials:
            x, y, z = [value(p, a+1) for p in triple]
            bits += str(int(z > 0 and 25*z*z >= 16*x*y))
        if a == -1:
            assert bits == row["initial"]
        elif bits != last:
            events.append([str(a), bits, side, cause])
        last = bits
    assert events == row["events"]


def controls(mats, layers, head, validation, row, balanced):
    def check(g, record):
        full = order(g, validation)
        assert full[:16] == record["reference"]
        m = len(discordances(head, full))
        hits = len(set(head[:16]).intersection(full[:16]))
        assert (m, hits) == (record["m"], record["hits"])
        flags = rank_bits(m, hits)
        for name, (x, y, z) in zip(("cos", "raw"), forms(g, head[:16], full[:16])):
            cosine = Decimal(z)/Decimal(x*y).sqrt()
            assert abs(cosine-Decimal(str(record[name]))) < Decimal("5.01e-13")
            flags += str(int(cosine >= Decimal(".8")))
        assert flags == record["flags"]

    for name, p, q in (("1/16", 1, 256), ("1", 1, 1), ("16", 256, 1)):
        check([k*q*q+b*p*q+t*p*p for k, b, t in zip(*mats)], row["controls"][name])
    for name, levels in (("common", [(mats[0], mats[2])]), ("layer", layers)):
        g = list(map(Decimal, mats[1]))
        for (k, q), r in zip(levels, balanced[name]["r"], strict=True):
            a, b = [sum(z[index(i, j)] for i in validation for j in validation) for z in (k, q)]
            assert min(a, b) > 0
            s = (Decimal(a)/b).sqrt()
            assert abs(s.sqrt()-Decimal(str(r))) < Decimal("5.01e-10")
            g = [u+v/s+w*s for u, v, w in zip(g, k, q)]
        check(g, balanced[name])


def quartz(mats, head, row):
    seen = []
    for cell, _, side, cause in row["events"]:
        if cause not in ("19=25", "25=56"):
            continue
        at = []
        for a in (int(cell), int(cell)+1):
            full = order([value(p, a) for p in zip(*mats)], [64])
            at.append((full[15:17], len(set(head[:16]).intersection(full[:16]))))
        assert side == "L" and min(at) == at[0]
        seen.append(at)
    assert seen == [[([19, 25], 11), ([25, 19], 12)], [([25, 56], 12), ([56, 25], 11)]]
    print("70-quartz1 first query hits at lower and upper ties", *(min(pair)[1] for pair in seen))


def counts(states):
    return [sum(map(int, column)) for column in zip(*states)]


def profile(rows, lo, hi):
    def at(row, point, right):
        bits = row["initial"]
        for cell, after, side, _ in row["events"]:
            c = int(cell)
            if c < point or (c == point and (right or side == "R")):
                bits = after
        return bits

    # Sample every exact tie and every interval, separately for each row.
    points = [(lo, False), (hi, False)]
    for row in rows:
        for cell, *_ in row["events"]:
            a = int(cell)
            assert a not in (lo, hi)
            if lo < a < hi:
                points.extend([(a, False), (a, True)])
    states = [[at(r, p, right) for r in rows] for p, right in points]
    totals = [counts(s) for s in states]
    low, high = [list(map(f, zip(*totals))) for f in (min, max)]
    always, possible = [counts(["".join(map(f, zip(*series))) for series in zip(*states)])
                        for f in (min, max)]
    return low, high, always, possible


def report(rows, balances):
    lines = iter((S/"report.txt").read_text().splitlines()[1:])
    for query in ("single", "average", "both"):
        for model in ("70", "160", "both"):
            subset = [(t, q) for t in rows for q in rows[t]
                      if query in (q, "both") and model in (t.split("-")[0], "both")]
            bank = [rows[t][q] for t, q in subset]
            assert next(lines).split() == [query, model, "requests", str(len(subset))]
            for name in ("1/16", "1", "16", "common", "layer"):
                stats = [(balances[t][q] if name in ("common", "layer") else
                          rows[t][q]["controls"])[name] for t, q in subset]
                totals = counts([s["flags"] for s in stats])
                assert next(lines).split()[:6] == [name, *map(str, totals)]
                if model == "both" and query != "both" and name in ("common", "layer"):
                    print(query, name, totals)
            for name, lo, hi in (("ray", -1, D), ("window", D//257, 256*D//257)):
                low, high, always, possible = profile(bank, lo, hi)
                changed = [p-a for p, a in zip(possible, always)]
                assert next(lines).split() == list(map(str, [name, *low, "to", *high, "changed", *changed]))
                if model == "both" and name == "ray":
                    print(query, "max", high, "possible", possible, "always", always)
            ns, nr, nc = [sum(r[k] for r in bank) for k in ("swaps", "opposite_sign", "changes")]
            labels = [e[0] for r in bank for e in r["events"]]
            assert len(labels) == len(set(labels))
            line = f"swaps {ns} opposite {nr} set changes {nc} labels {len(labels)}"
            assert next(lines).strip() == line
            if query == model == "both":
                print(line)


def exceptions(rows, balances):
    outside, changes = set(), []
    for task, pair in rows.items():
        for tag, row in pair.items():
            flags = [row["initial"]]+[e[1] for e in row["events"]]
            changes.extend(sum(x != y for x, y in zip(u, v)) for u, v in zip(flags, flags[1:]))
            for j, values in enumerate(zip(*flags)):
                assert balances[task][tag]["common"]["flags"][j] in values
                if balances[task][tag]["layer"]["flags"][j] == "1" and "1" not in values:
                    outside.add((tag, task, j))
    assert outside == {("single", "160-math", 0), ("single", "160-wiki2", 1),
                       ("single", "160-wiki1", 3), ("average", "70-program1", 2)}
    assert (changes.count(1), changes.count(2)) == (288, 22)
    print("Individual flag flips", sum(changes), "layer successes outside the ray", len(outside))


def main():
    assert __debug__
    saved = json.loads((S/"path.json").read_bytes())
    rows = saved["rows"]
    balances = json.loads((S/"balance.json").read_bytes())
    assert saved["bits"] == BITS and len(rows) == 32 and rows.keys() == balances.keys()
    for task, pair in rows.items():
        h, mats, layers = load(task)
        for tag, validation in (("single", [64]), ("average", range(64, 68))):
            head = order(h, validation)
            path(mats, head, validation, pair[tag])
            controls(mats, layers, head, validation, pair[tag], balances[task][tag])
            if (task, tag) == ("70-quartz1", "single"):
                quartz(mats, head, pair[tag])
    report(rows, balances)
    exceptions(rows, balances)


if __name__ == "__main__":
    main()
