"""Independent order and attainment check using only the archived observations."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
import json
from math import comb, factorial, isqrt, lcm, sqrt
from pathlib import Path

SPAN = Path(__file__).resolve().parents[2] / "span"
I, J, E = range(64), range(4), Q(1, 1024)
MIX = [tuple(J)] + [(j,) for j in J]


def mask(ids):
    return sum(1 << i for i in ids)


def root(x, up=False):
    return Q(isqrt((x.numerator << 160) // x.denominator) + int(up), 1 << 80)


def det(a):
    """Integer determinant after common scaling. Check all earlier pivots."""
    scale = lcm(*(x.denominator for row in a for x in row))
    m = [[x.numerator*(scale//x.denominator) for x in row] for row in a]
    prev = 1
    for k in range(len(a)-1):
        p = m[k][k]
        assert p > 0
        for i, j in product(range(k+1, len(a)), repeat=2):
            m[i][j], r = divmod(p*m[i][j]-m[i][k]*m[k][j], prev)
            assert r == 0
        prev = p
    return m[-1][-1]


def panel(z, groups):
    classes = [tuple(g) for g in groups]
    used = {i for g in classes for i in g}
    classes += [(i,) for i in range(68) if i not in used]
    assert sorted(i for g in classes for i in g) == list(range(68))
    label = {i: g for g in classes for i in g}
    query = [label[64+j] for j in J]
    basis = [j for j in J if query.index(query[j]) == j]
    h = z["H"]["full"]
    h = [[(Q(h[j][k])+Q(h[k][j]))/2 for k in J] for j in J]
    diag = [h[j][j] for j in J]
    # Half the diagonal allowance, copied across each repeated query class.
    a = [[h[j][k]+int(query[j] == query[k])*E*diag[j]/2 for k in J] for j in J]
    b = [[a[j][k] for k in basis] for j in basis]
    assert det(b) > 0
    for j, k in product(J, repeat=2):
        assert (a[j][k]-h[j][k])**2 <= E**2*diag[j]*diag[k]
        assert a[j][k] == a[k][j] == a[query.index(query[j])][k]

    def intervals(active):
        live = {query[j] for j in active}
        assert sum(h[j][k]-E*root(diag[j]*diag[k], True)
                   for j, k in product(active, repeat=2)) > 0
        outer, inner = {}, {}
        for g in classes:
            ids = tuple(sorted(i for i in g if i < 64))
            if not ids:
                continue
            n, = {Q(z["n"]["full"][i]) for i in ids}
            d, = {tuple(map(Q, z["d"]["full"][i])) for i in ids}
            assert n > 0
            v = sum(d[j] for j in active)
            r = E*sum(root(n*diag[j], True) for j in active)
            values = [x*abs(x)/length for x in (v-r, v+r) for length in (n-n*E, n+n*E)]
            outer[ids] = min(values), max(values)

            def end(s):
                if g in query:
                    t = query.index(g)
                    return a[t], a[t][t]
                for k in range(10):
                    step = s*E/(1 << k)
                    row = [d[j]+step*root(n*diag[j]) if query[j] in live else d[j] for j in J]
                    x = sum(row[j] for j in active)
                    length = n*(1-step if x >= 0 else 1+step)
                    short = [row[j] for j in basis]
                    if det([u+[y] for u, y in zip(b, short)] + [short+[length]]) >= 0:
                        return row, length
                raise AssertionError("missing feasible endpoint")

            scores = []
            for s in (-1, 1):
                row, length = end(s)
                assert abs(length-n) <= E*n
                for j in J:
                    assert row[j] == row[query.index(query[j])]
                    assert (row[j]-d[j])**2 <= E**2*n*diag[j]
                x = sum(row[j] for j in active)
                scores.append(x*abs(x)/length)
            inner[ids] = min(scores), max(scores)
            assert min(values) <= min(scores) <= max(scores) <= max(values)
        for u, v in permutations(outer, 2):
            if outer[u][1] >= outer[v][0]:
                assert inner[u][1] > inner[v][0]
                if outer[v][1] >= outer[u][0]:
                    assert max(u) < min(v) or max(v) < min(u)
        return outer, inner

    return intervals


def forward(outer, head):
    """Propagate counts and inversion extremes by the IDs already placed."""
    later = {i: mask(head[j+1:]) for j, i in enumerate(head)}
    members = {g: mask(g) for g in outer}
    before = {g: sum(members[u] for u in outer if outer[u][0] > outer[g][1])
              for g in outer}
    forced = {i: before[g] | mask(j for j in g if j < i) for g in outer for i in g}
    after = {i: mask(j for j in I if forced[j] >> i & 1) for i in I}
    allowed = mask(i for i in I if forced[i].bit_count() < 16)
    required = mask(i for i in I if after[i].bit_count() >= 48)
    proposals = comb((allowed ^ required).bit_count(), 16-required.bit_count())
    assert required & allowed == required and proposals <= 2000
    potential = sum((later[i] & ~after[i]).bit_count() for i in I)

    states = [{} for _ in range(65)]
    states[0][0, 0] = 1, 0, 0
    for depth in I:
        for (used, winners), (count, low, high) in states[depth].items():
            remaining = [g for g in outer if not members[g] & used]
            first = [g for g in remaining if not before[g] & ~used]
            assert first
            take = max(0, 16-depth)

            def append(ids, selected, ways, lo, hi):
                key = used | mask(ids), winners | mask(selected)
                dest = states[depth+len(ids)]
                cost = sum((later[i] & used).bit_count() for i in ids)
                c, l, h = dest.get(key, (0, 2017, -1))
                dest[key] = c+count*ways, min(l, low+cost+lo), max(h, high+cost+hi)

            # Collapse a freely sortable prefix when it precedes all other rows.
            batch = sum(members[g] for g in first)
            if (len(first) > 1 and len(first) == batch.bit_count()
                    and all(before[g] & batch == batch for g in remaining if g not in first)):
                ids = [g[0] for g in first]
                a = min(take, len(ids))
                b = len(ids)-a
                for selected in combinations(ids, a):
                    win = mask(selected)
                    cross = sum((later[i] & win).bit_count() for i in ids if i not in selected)
                    append(ids, selected, factorial(a)*factorial(b),
                           cross, cross+comb(a, 2)+comb(b, 2))
            else:
                for g in first:
                    fixed = sum(later[j] >> i & 1 for i, j in combinations(g, 2))
                    append(g, g[:take], 1, fixed, fixed)
    assert all(used == mask(I) and w.bit_count() == 16 for used, w in states[64])
    by_mask = {w: x for (_, w), x in states[64].items()}
    return by_mask, dict(allowed=allowed, required=required, proposals=proposals,
                         potential_inversions=potential, filtered=len(by_mask))


def check_order(order, head, inner):
    assert sorted(order) == list(I)
    index = {i: g for g in inner for i in g}
    seq = list(dict.fromkeys(index[i] for i in order))
    assert [i for g in seq for i in g] == order
    step = min(inner[u][1]-inner[v][0] for u, v in combinations(seq, 2))/64
    assert step > 0
    value = inner[seq[-1]][0]
    for u in reversed(seq[:-1]):
        value = max(inner[u][0], value+step)
        assert value <= inner[u][1]
    rank = {i: k for k, i in enumerate(head)}
    return sum(rank[i] > rank[j] for i, j in combinations(order, 2))


def examples(i, identities, active, head, outer, by_mask, count, high, potential):
    if i == 6 and active == (0,):
        ids = (58, 62, 13)
        assert tuple(j for j in head if j in ids) == ids
        allowed = {p for p in permutations(ids)
                   if all(outer[(u,)][1] >= outer[(v,)][0] for u, v in combinations(p, 2))}
        assert allowed == {ids, (62, 58, 13), (58, 13, 62)}
        assert outer[(58,)][0] > Q(187, 10) > outer[(13,)][1]
        assert (potential, high) == (211, 210)
        print("6 Q1 pair bound and attainable maximum", potential, high)
    if i == 11 and identities and active == (2,):
        for a in ((2, 18), (23,)):
            assert {g for g, (l, h) in outer.items()
                    if l <= outer[a][1] and h >= outer[a][0]} == {(2, 18), (23,)}
        print("11 Q3 with identities", count, "orders")
    if i == 14 and active == (2,):
        if identities:
            assert len(by_mask) == count == 1
        else:
            assert len(by_mask) == comb(19, 16)
            assert count == factorial(19)*factorial(16)*factorial(15)*factorial(14)
            assert {x[0]*len(by_mask) for x in by_mask.values()} == {count}
        print("14 Q3", "identities" if identities else "unrestricted", len(by_mask), "masks")


def check(z, groups, saved):
    assert (saved["idx"], saved["subject"], saved["identities"]) == (z["idx"], z["subject"], groups)
    keys = [[Q(x/sqrt(n)) for x in row]
            for n, row in zip(z["n"]["head"], z["d"]["head"], strict=True)]
    scale = lcm(*(x.denominator for row in keys for x in row))
    assert [[x*scale for x in row] for row in keys] == z["tables"][0]
    build = panel(z, groups)
    totals = Counter()
    for active, q in zip(MIX, saved["requests"], strict=True):
        assert q["p"] == [int(j in active) for j in J]
        scores = [sum(row[j] for j in active) for row in keys]
        head = sorted(I, key=scores.__getitem__, reverse=True)
        assert q["head"] == head and q["head_distinct"] == len(set(scores))
        outer, inner = build(active)
        by_mask, obs = forward(outer, head)
        assert obs == q["obs"] and len(by_mask) == len(q["results"])
        assert {r["full"] for r in q["results"]} == by_mask.keys()
        hits = {w: (mask(head[:16]) & w).bit_count() for w in by_mask}
        for r in q["results"]:
            assert by_mask[r["full"]] == (r["count"], r["minimum"], r["maximum"])
            assert hits[r["full"]] == r["hits"]
        count = sum(x[0] for x in by_mask.values())
        low, high = min(x[1] for x in by_mask.values()), max(x[2] for x in by_mask.values())
        orders = q["orders"]
        assert count == orders["count"]
        assert low == orders["minimum"] == check_order(orders["best"], head, inner)
        assert high == orders["maximum"] == check_order(orders["worst"], head, inner)
        flags = dict(kendall=1-Q(2*high, comb(64, 2)) >= Q(1, 2),
                     recall=min(hits.values()) >= 12, exact=min(hits.values()) == 16)
        assert all(q["outcomes"][k] == v for k, v in flags.items())
        totals.update(flags)
        totals.update(requests=1, proposals=obs["proposals"], masks=len(hits),
                      improved=high < obs["potential_inversions"])
        examples(z["idx"], bool(groups), active, head, outer, by_mask, count,
                 high, obs["potential_inversions"])
    return totals


def main():
    rays, repeats, data = [json.loads((SPAN / name).read_bytes())
                           for name in ("rays.json", "qwen-classes.json", "order-range.json")]
    assert len(rays) == 26
    changed = {r["idx"]: r for r in data["adjusted"]}
    assert set(changed) == {11, 14} and len(data["adjusted"]) == 2
    free, tied = Counter(), Counter()
    for i, (z, r, q) in enumerate(zip(rays, repeats, data["unrestricted"], strict=True)):
        assert i == z["idx"] == r["idx"] and bool(r["repeated"]) == (i in changed)
        base = check(z, [], q)
        free.update(base)
        tied.update(check(z, r["repeated"], changed[i]) if r["repeated"] else base)
    for label, counts in (("unrestricted", free), ("identities", tied)):
        print(label, dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
