"""Exact replay via sum/difference geometry, independent of the scalar verifier."""
from collections import Counter, deque
from fractions import Fraction
from math import isqrt

from receipt import panels, reference


def gram(source):
    """Query-first Bareiss elimination. Preserve the Schur block at the bank."""
    raw = reference(source)
    unit = max(d for row in raw for n, d in row)
    g = [tuple(n*(unit//d) for n, d in row) for row in raw]
    assert g == list(zip(*g))
    basis = {}
    for i in [*range(64, 68), *range(64)]:
        basis.setdefault(g[i], len(basis))
    reps = [g.index(row) for row in basis]
    index = [basis[row] for row in g]
    rank = len(set(index[64:]))
    n = len(basis)
    assert rank < n
    a = [[g[i][j] for j in reps] for i in reps]
    pivot = 1
    for k in range(n):
        if k == rank:
            det = pivot
            r = [[0 if min(i, j) < rank else a[min(i, j)][max(i, j)]
                  for j in index[:64]] for i in index[:64]]
            p = [[det*g[i][j]-r[i][j] for j in range(64)] for i in range(64)]
        nxt = a[k][k]
        assert nxt > 0
        for i in range(k+1, n):
            for j in range(i, n):
                a[i][j], rem = divmod(nxt*a[i][j]-a[k][i]*a[k][j], pivot)
                assert rem == 0
        pivot = nxt
    return [row[:64] for row in g[:64]], unit, p, r, rank


def upper(n):
    return isqrt(n-1)+1 if n else 0


def squared(a, b):
    return (0 if a <= 0 <= b else min(a*a, b*b)), max(a*a, b*b)


def radial(z):
    """Inner and outer bounds on the squared length of the common sum."""
    if len(z) < 2:
        x = sum(z)
        return (x, x), (x, x)
    lo = sum(map(isqrt, z))
    hi = lo+len(z)
    m = isqrt(max(z))
    return (max(0, 2*(m+1)-lo)**2, lo*lo), (max(0, 2*m-hi)**2, hi*hi)


def classify(known, inner, outer, stats):
    """Split on t = <2u,d>. Universal signs use the outer band.

    The two updates have sum v and difference w. d is the hidden part of w.
    m is the known hidden part of v. a = <m,d>, h = |d|^2, e = |m|^2.
    s, f and c are squared lengths and dot for their visible parts.
    """
    s, f, c, h, e, a = known
    assert h > 0 and s+f > 2*abs(c) and h*e >= a*a
    base = h*s
    D = h*(f+h)
    cutoff = 1600*D*D
    b = h*e-a*a
    b0, b1 = isqrt(b), upper(b)
    l, u = (4*h*x for x in outer)
    i, j = (4*h*x for x in inner)
    assert 0 <= l <= i <= j <= u

    def sign(r0, r1, t0, t1):
        # R=h|v|^2, D=h|w|^2, T=h<v,w>. t0,t1 enclose T^2.
        q0, q1 = squared(9*r0-41*D, 9*r1-41*D)
        if r0 > D and q0+576*t0 > cutoff:
            return 1
        if r1 < D or q1+576*t1 < cutoff:
            return 2
        return 0

    def point(t):
        # At fixed t the attainable R form a segment. Test both endpoints
        # and the quadratic minimum if it lies in the segment.
        L, U = max(0, i-t*t), j-t*t
        low = max(0, isqrt(L)-b1, b0-upper(U))
        high = max(0, upper(L)-b0, b1-isqrt(U))
        r = base+(a+t)**2
        largest = r+(b0+isqrt(U))**2
        smallest = r+high*high
        z = (h*(c+a+t))**2
        flags = sign(r+low*low, smallest, z, z)
        flags |= sign(largest, r+(b1+upper(U))**2, z, z)
        if 9*smallest <= 41*D <= 9*largest and 576*z < cutoff:
            flags |= 2
        return flags

    edge = upper(u)
    pending = deque([(-edge, edge, 0)])
    witnesses = cover = 0
    while pending:
        x, y, depth = pending.popleft()
        stats["intervals"] += 1
        stats["depth"] = max(stats["depth"], depth)
        t = (x+y)//2
        if t*t <= j:
            witnesses |= point(t)
            if witnesses == 3:
                return "both"
        lo, hi = squared(x, y)
        if lo > u:
            continue
        left, right = squared(a+x, a+y)
        w0, w1 = squared(h*(c+a+x), h*(c+a+y))
        top = upper(u-lo)
        bottom = isqrt(max(0, l-hi))
        result = sign(base+left+max(0, bottom-b1, b0-top)**2,
                      base+right+(b1+top)**2, w0, w1)
        if result:
            cover |= result
        else:
            assert x < t < y and depth < 60
            pending.extend(((x, t, depth+1), (t, y, depth+1)))
    assert cover in (1, 2) and (cover | witnesses) == cover
    return "yes" if cover == 1 else "no"


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def mul(g, a):
    return [dot(row, a) for row in g]


def bound(start, z, order, c, r, h, measured, stats):
    """Certify the submitted h+1 lower bound directly at h."""
    if h == 0:
        return  # The prefix check already proved both signs.
    assert 0 < h < len(order)
    unpaid = sum(map(isqrt, z))-sum(map(upper, z[:h]))
    assert unpaid >= 2*upper(max(z))
    shift = sum(map(upper, z[:h]))
    if measured:
        degrees = []
        for i in order:
            entries = sorted(c[i]*c[k]*r[i][k] for k in order if k != i)
            degrees.append(c[i]**2*r[i][i]+sum(entries[len(order)-h:]))
        shift = min(shift, upper(sum(sorted(degrees)[-h:])))
    assert unpaid > shift
    ball = (0, (unpaid-shift)**2)
    assert classify(start, ball, ball, stats) == "both"


def prefixes(p, r, c, d, result, stats):
    v, w = [x+y for x, y in zip(c, d)], [x-y for x, y in zip(c, d)]
    seen = [i for i in range(64) if w[i]]
    left = [i for i in range(64) if not w[i] and r[i][i]]
    order = sorted(left, key=lambda i: (-c[i]**2*r[i][i], i))
    assert order == result["order"] and len(seen) == result["switch"]
    z = [c[i]**2*r[i][i] for i in order]
    pw, rw = mul(p, w), mul(r, w)
    fixed = dot(v, mul(p, v)), dot(w, pw), dot(v, pw), dot(w, rw)
    e = sum(v[i]*v[k]*r[i][k] for i in seen for k in seen)
    a = sum(v[i]*rw[i] for i in seen)
    start = (*fixed, e, a)
    chain = []
    for j in range(len(order)+1):
        answer = classify((*fixed, e, a), *radial(z[j:]), stats)
        chain.append(answer)
        if answer != "both":
            break
        i = order[j]
        e += 2*v[i]*sum(v[k]*r[i][k] for k in seen)+v[i]**2*r[i][i]
        a += v[i]*rw[i]
        seen.append(i)
    assert chain == result["chain"] and len(seen) == result["charged"]
    assert (chain[-1] == "yes") == result["truth"]
    low, strong = result["required"], result["measured_bound"]
    assert 0 <= low <= strong <= j and (low == 0) == (j == 0)
    if j:
        bound(start, z, order, c, r, low-1, False, stats)
        bound(start, z, order, c, r, strong-1, True, stats)
    return j, low, strong


def mask(m):
    assert 0 < m < 1 << 64 and m.bit_count() == 16
    return [3 if m >> i & 1 else -1 for i in range(64)]


def audit(source, results, costs, counts, stats):
    g, unit, p, r, rank = gram(source)
    items = iter(results)
    prior = set()
    for row in source["rows"]:
        a, b = row["a"], row["b"]
        assert (a, b) not in prior
        prior.add((a, b))
        c, d = mask(a), mask(b)
        gc, gd = mul(g, c), mul(g, d)
        x, y, z = dot(c, gc), dot(d, gd), dot(c, gd)
        assert min(x, y) > 0 and 25*z*z != 16*x*y
        passed = z > 0 and 25*z*z > 16*x*y
        assert passed == row["truth"]
        counts["pairs"] += 1
        if row["status"] != "variable":
            assert row["status"] == ("constant_yes" if passed else "constant_no")
            counts[row["status"]] += 1
            continue
        switch = Fraction(x+y-2*z, 16*unit)
        assert switch == Fraction(row["switch"])
        n = (a ^ b).bit_count()
        assert n == row["count"]
        approved = any(Fraction(cut) > switch for lam, cut in row["points"])
        assert approved == row["admissions"][0][1]["answer"]
        counts["screened"] += 1
        if approved:
            assert passed
            counts["approved"] += 1
            counts["prior_rows"] += n
            continue
        item = next(items)
        assert rank == 4 and (a, b, passed) == (item["a"], item["b"], item["truth"])
        j, low, strong = prefixes(p, r, c, d, item, stats)
        costs[passed].update(pairs=1, both=int(j > 0), switched=n, lengths=low,
                             measured=strong, common=j)
        if n+j == 64:
            print("all 64", source["subject"], a, b, n, j, low, strong, passed)
    assert next(items, None) is None


def main():
    counts, stats = Counter(), Counter()
    costs = [Counter(), Counter()]
    for source, results in panels():
        audit(source, results, costs, counts, stats)
    print("earlier stages", dict(counts))
    allcost = costs[0]+costs[1]
    for label, result in zip(("fail", "pass", "total"), [*costs, allcost]):
        print(label, dict(result))
    base = counts["prior_rows"]+allcost["switched"]
    print("lower and upper rows", base+allcost["measured"], base+allcost["common"])
    print("direct, after prechecks, switch fallback", 64*counts["pairs"],
          64*counts["screened"], counts["prior_rows"]+64*allcost["pairs"])
    print("independent geometry", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
