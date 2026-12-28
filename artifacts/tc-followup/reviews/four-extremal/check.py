"""Check the claimed cuts against the full cells at exactly those radii."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import ceil, sqrt
import sys

from completion import E, adversary, independent_lower, moments
from geometry import U, cover, paths, radius, select, witness
from reference import X, archive, measured, read

SPAN = X/"span"
sys.path[:0] = [str(SPAN), str(X/"probes")]
import diagnostic
import checked_screen

RADII = (F(0), F(1, 16), F(1, 4), F(1))


def replay(rec):
    """Run the actual two predicates on the required set pairs only."""
    n, d, h = moments(rec)
    plain = diagnostic.prepare(d, n, h, E)
    trial = checked_screen.Gram(d, n, h, E)
    assert plain.feasible and trial.ok == (rec["idx"] != 14)
    if not trial.ok:
        assert n[2] == h[2][2] == d[2][2] and abs(h[2][0]-d[2][0]) == F(1, 1 << 40)

    @lru_cache(maxsize=None)
    def flags(pair):
        ids = [[j for j in range(64) if mask >> j & 1] for mask in pair]
        span = plain.check(*ids)["span_residual"]
        if not trial.ok:
            return dict(span=span, union=span, status="unsupported")
        result = trial.decide(*ids)
        label = result["exact"]["answer"]
        return dict(span=span, union=span or result["box"] == "guaranteed",
                    box=result["box"], status=label, exact=label == "guaranteed")
    return flags


def threshold(z, ray=False):
    if not z or z["radius"] is None:
        return F(1), True
    return F(z["radius"]), not (z if ray else z["witness"])["hit"]


def region(t, closed):
    if not t and not closed:
        return "empty"
    return "[0,"+str(t)+("]" if closed else ")")


def rays(runs, ok):
    first = []
    prefix = set()
    for j, path in enumerate(runs):
        for r, after, pair in path:
            if not ok(pair):
                first.append((r, after, j, pair))
                break
            prefix.add(pair)
        else:
            first.append(None)
    return first, prefix


def compare_reference(rec, sharp, runs, pairs, actual, scale, counts):
    i = rec["idx"]
    fixed, _ = read(SPAN/f"regions/region-{i:02}.json.gz")
    assert fixed["idx"] == i and fixed["subject"] == rec["subject"]
    assert fixed["scale"] == scale and fixed["sha256"] == sharp["sha256"]
    assert set(map(F, fixed["regions"])) == set(RADII[1:])
    tm, cm = threshold(sharp)
    tr, cr = threshold(sharp["ray"], True)
    assert actual(select(rec["tables"], U))[0] == (tm > 0 or cm)
    for name, row in fixed["regions"].items():
        t = F(name)
        active = [actual(pair) for path in runs for r, after, pair in path if (r, after) <= (t, False)]
        assert row["ray"] == all(z[0] for z in active) == ((t, True) <= (tr, cr))
        assert row["ray_low"] == min(z[1] for z in active)
        m, p = row["arg"]
        assert select(rec["tables"], p) == tuple(m) and radius(p) <= t
        good = (t, True) <= (tm, cm)
        assert row["status"] == ("complete" if good else "witness")
        assert actual(tuple(m)) == (good, row["low"])
        if good:
            verified = pairs(t, True)
            assert len(verified) == row["pairs"]
            assert sha256(str(sorted(verified)).encode()).hexdigest() == row["digest"]
            assert all(actual(v)[0] for v in verified)
            assert min(actual(v)[1] for v in verified) == row["low"]
        counts["balls", good] += 1


def one(rec, counts, lower_stats, answers, high):
    i = rec["idx"]
    archive(rec)
    paid, _ = read(SPAN/f"regions/paid-{i:02}.json")
    sharp, _ = read(SPAN/f"regions/critical-{i:02}.json")
    assert all(z["idx"] == i and z["subject"] == rec["subject"] for z in (paid, sharp))
    assert paid["nominal"] == ("exact" in paid) == (i != 14)
    pairs = cover(rec["tables"])
    runs = list(paths(rec))
    counts["runs"] += sum(map(len, runs))
    assert {f"{a}-{b}" for run in runs for _, _, (a, b) in run} == set(rec["entries"])
    flags = replay(rec)
    actual, scale, rank, gap = measured(rec, sharp["sha256"])
    assert rank == {11: 66, 14: 4}.get(i, 68)
    high["gap"] = max(high["gap"], gap)
    compare_reference(rec, sharp, runs, pairs, actual, scale, counts)
    firsts = {}
    for name in ("span", "union", "exact", "realized"):
        if name == "exact" and i == 14:
            continue
        if name == "realized":
            obj = sharp
            def good(v):
                return actual(v)[0]
        else:
            obj = paid[name]
            def good(v):
                return flags(v)[name]
        witness(rec["tables"], obj)
        w = obj["witness"]
        t, closed = threshold(obj)
        on_ball = pairs(t, closed)
        assert all(good(v) for v in on_ball)
        counts[name, "simplex_pairs"] += len(on_ball)
        if w:
            bad = tuple(w["masks"])
            assert not good(bad) and bad not in on_ball
            limit = select(rec["tables"], w["limit"])
            assert good(limit) == closed == (limit in on_ball)
            if name == "realized":
                assert actual(bad)[1] == w["cos"]
            else:
                assert flags(bad) == w["check"]
        first, prefix = rays(runs, good)
        firsts[name] = first
        ray = obj["ray"]
        expected = None if not ray else (F(ray["radius"]), not ray["hit"], ray["ray"], tuple(ray["masks"]))
        assert min((x for x in first if x), default=None) == expected
        for tag, key in (("simplex", (t, closed)), ("joint", threshold(ray, True))):
            answers[name, tag].append(key)
        answers[name, "individual"].extend(x[:2] if x else (F(1), True) for x in first)

        if name in ("union", "exact"):
            assert w
            e = E if name == "union" else F(0)
            lower = independent_lower(rec, e)
            upper = adversary(rec, e)
            for v in on_ball | prefix:
                lam = lower(v)
                assert lam
                lower_stats[name, lam] += 1
                if lam != 1:
                    assert i == 12 and v == tuple(paid["span"]["witness"]["masks"])
                    print("weighted", i, name, *v, lam)
            high[name, "simplex"] = max(high[name, "simplex"], upper(bad, -256 if i == 11 and e else 0))
            for x in first:
                if x:
                    high[name, "individual"] = max(high[name, "individual"], upper(x[3]))
            if e:
                assert (t, closed) <= threshold(sharp)
                assert (threshold(paid["span"]) != (t, closed)) == (i == 12)
                if i != 14:
                    assert (threshold(paid["exact"]) != (t, closed)) == (i == 11)
                    assert (t, closed) <= threshold(paid["exact"])

    for j in range(4):
        a = firsts["union"][j]
        if i != 14:
            assert a == firsts["exact"][j]
        b = firsts["realized"][j]
        print("path", i, j, region(*a[:2]) if a else "[0,1]",
              region(*b[:2]) if b else "[0,1]", *(a[3] if a else ("-", "-")))
    counts["measured_pairs"] += actual.cache_info().currsize
    counts["paid_pairs"] += flags.cache_info().currsize


def main():
    recs, pin = read(SPAN/"rays.json")
    assert pin == "b989f8f565820657b635c3923eba33661e13580693722657f842673c4f4c3b10"
    assert [r["idx"] for r in recs] == list(range(26))
    counts, lower_stats, answers, high = Counter(), Counter(), defaultdict(list), Counter()
    print("path subject_id ray_id robust realized first_robust_head_mask first_robust_full_mask")
    for rec in recs:
        one(rec, counts, lower_stats, answers, high)
    for name, v in counts.items():
        print("checked", name, v)
    for (name, lam), v in sorted(lower_stats.items()):
        print("weighted trials", name, lam, v)
    print("largest measured discrepancy", format(sqrt(high["gap"]), ".12g"))
    for name in ("union", "exact"):
        for form in ("simplex", "individual"):
            cap = ceil(high[name, form]*10**10)
            print("adverse cosine cap", name, form, f"0.{cap:010}")
    print("method domain total empty open_positive max_below_one entire count_0 count_1/16 count_1/4 count_1")
    for (name, form), v in answers.items():
        print(name, form, len(v), v.count((0, False)), sum(t > 0 and not c for t, c in v),
              sum(t < 1 and c for t, c in v), v.count((1, True)),
              *(sum(x >= (r, True) for x in v) for r in RADII))


if __name__ == "__main__":
    assert __debug__
    main()
