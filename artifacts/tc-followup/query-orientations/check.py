"""A falsification study. The predictor sees the query, projected Gram and lengths."""
import csv
from math import fsum, sqrt
from pathlib import Path
import sys

X = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(X/"cutoff"))
from bank import banks
from panels import compare, query, scores, order, forms

DIMS = (64, 1024)


def predict(h, n, full_lengths, q):
    rank = order(h, n)
    sizes = scores(h, n)
    e = query(h, n)
    assert 0 < e < q
    v = [b for _, b in sizes]
    r = [a-b for a, b in zip(full_lengths, v)]
    assert min(r) > 0
    # k is the visible cosine. True score equals base + amplitude * hidden dot.
    k = [a/sqrt(b*e) for a, b in sizes]
    base = [a/sqrt(p*q) for (a, _), p in zip(sizes, full_lengths)]
    amp = [sqrt(x*(q-e)/(p*q)) for x, p in zip(r, full_lengths)]
    level = [x*y for x, y in zip(k, amp)]
    assert all(abs(z) < 1 for z in k)
    l2 = forms(h, rank, rank)[0]/16
    assert l2 > 0
    groups = ("box", "center64", "center1024", "signal64", "signal1024")
    points = {g: ([], [], []) for g in groups}
    for u, i in enumerate(rank):
        for z in range(u+1, 64):
            j = rank[z]
            b = base[i]-base[j]
            g = level[i]-level[j]
            a = amp[i]+amp[j]
            cross = u < 16 <= z
            if cross:
                dist = (v[i]+v[j]-2*h[i][j]) + (sqrt(r[i])+sqrt(r[j]))**2
                assert dist > 0
                weight = min(1., dist/(.36*l2))
            lower = b-a
            assert abs(lower) > 1e-13
            if lower > 0:
                continue
            pp = [1.]
            for gamma in (0., g):
                for d in DIMS:
                    p = 1.
                    if min(b, b+gamma) > 0:
                        p = a*a/(a*a+d*(b*b-min(0., gamma)**2))
                    assert 0 <= p <= 1
                    pp.append(p)
            for name, p in zip(groups, pp):
                all_pairs, cut, motion = points[name]
                all_pairs.append(p)
                if cross:
                    cut.append(p)
                    motion.append(weight*p)
    return rank, k, {name: [fsum(a)/505, fsum(b)/25, fsum(c)]
                     for name, (a, b, c) in points.items()}


def fit(y, k):
    a = fsum(t*t for t in y)/64
    b = fsum(t*s for t, s in zip(y, k))/64
    c = fsum(t*t for t in k)/64
    assert 0 <= a <= 1 and 0 <= c <= 1 and b*b <= a*c
    x = a if b <= 0 else (a-c+sqrt((a+c)**2-4*b*b))/2
    assert 0 < x <= a
    return a, x


def evaluate(label, task, l, kind, h, n, depth, full):
    f = [full[i][i] for i in range(64)]
    q = query(full, n)
    rank, k, prices = predict(h, n, f, q)
    # Reveal full scores only for validation.
    ref = order(full, n)
    disc, hits, angle, raw = compare(rank, ref, full)
    truth = [disc < 505, hits >= 12, angle >= .8]
    marks = {}
    for name, values in prices.items():
        threshold = 1. if name == "box" else .05
        assert all(abs(s-threshold) > 1e-9 or name == "box" for s in values)
        released = [z < threshold for z in values]
        if name == "box":
            assert all(not a or b for a, b in zip(released, truth))
        marks[name] = "".join(("+" if b else "!") if a else "-"
                              for a, b in zip(released, truth))
    v = q-query(h, n)
    y = [(a-b)/sqrt((u-w)*v) for (a, u), (b, w) in zip(scores(full, n), scores(h, n))]
    a, x = fit(y, k)
    return dict(group=label, task=task, query=n, method=kind, blocks=l, depth=depth,
                disc=disc, hits=hits, cosine=f"{angle:.9f}", energy=f"{a:.12f}",
                profiled=f"{x:.12f}", **marks)


def collect():
    for group, task, name, l, parts, full in banks():
        for n in (1, 4):
            if name == "all":
                yield evaluate(group, task, l, "key", parts[0], n, l, full)
                continue
            q = query(full, n)
            yield evaluate(group, task, l, "head", parts[0], n, 0, full)
            d = next(i for i, h in enumerate(parts) if 10*query(h, n) >= 9*q)
            yield evaluate(group, task, l, "suffix", parts[d], n, d, full)


if __name__ == "__main__":
    assert __debug__
    out = None
    for result in collect():
        if out is None:
            out = csv.DictWriter(sys.stdout, fieldnames=list(result), lineterminator="\n")
            out.writeheader()
        out.writerow(result)
