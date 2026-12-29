"""Verify a restricted fibers run against direct row intersections and peel it."""
from collections import Counter, defaultdict
from math import comb, isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint-search"))

from degrees import core
from separated import Field, check


def prime(q):
    return all(q % d for d in range(2, isqrt(q)+1))


ENDPOINTS = ("twin", "opposite", "nearest")


def allowed(mode, q, key):
    if mode in ENDPOINTS:
        if mode == "opposite":
            return key[0] + key[1] == (q-7)//4
        return key[0] == key[1] and (mode != "nearest" or abs(8*key[0]+7-q) <= 4)
    m = [abs(8*key[i]+7-q) for i in (0,2,3)]
    if mode == "three":
        return len(set(m)) == 1
    check(mode == "near", "slice name")
    return max(m) <= 8


def reference(field, mode, minimum):
    q = field.q
    lists = defaultdict(list)
    scanned = 0
    for a in range(2, q):
        for z in range(2, q):
            if z == a:
                continue
            key = field.key(a, z)
            if mode in ENDPOINTS:
                scanned += allowed(mode, q, key)
            # The triple scan includes the unique u yielding z=1 for each eligible a.
            elif z == (2 if a != 2 else 3):
                scanned += allowed(mode, q, [key[0]]*4)
            if mode not in ENDPOINTS:
                scanned += allowed(mode, q, (key[0],0,key[2],key[2]))
            if allowed(mode, q, key):
                lists[a, key].append(z)
    lengths = list(map(len, lists.values()))
    counts = [sum(comb(n, r) for n in lengths) for r in (2, 3, 4)]
    return ({k: v for k, v in lists.items() if len(v) >= minimum},
            [scanned, *counts, max(lengths, default=0)] +
            ([] if mode in ENDPOINTS else [sum(lengths)]))


def run(stream, mode, minimum, lo, hi):
    fields = iter(q for q in range(lo, hi) if q % 4 == 3 and prime(q))
    stats, hist = Counter(), Counter()
    for q in fields:
        field = Field(q)
        lists, plain = {}, {}
        for line in stream:
            tag, *items = line.split()
            p, *values = map(int, items)
            check(p == q, "field order")
            if tag == "summary":
                summary = values
                break
            a, *zs = values
            check(tag == "fiber" and len(zs) >= minimum and
                  zs == sorted(set(zs)), "fiber")
            key = field.key(a, zs[0])
            check(allowed(mode, q, key) and (a, key) not in lists, "slice")
            lists[a, key] = zs
            for z in zs:
                check(1 < a < q and 1 < z < q and a != z and
                      (a, z) not in plain and field.key(a, z) == key, "key")
                plain[a, z] = (a, key)
        else:
            raise ValueError("missing summary")
        for r in range(minimum, 5):
            check(summary[r-1] == sum(comb(len(zs), r) for zs in lists.values()),
                  "summary mismatch")
        if q < 500:
            check((lists, summary) == reference(field, mode, minimum), "direct replay")
            stats["all_pairs"] += 1
        stats["fields"] += 1
        stats["scanned"] += summary[0]
        stats["lists"] += len(lists)
        stats["checked_edges"] += len(plain)
        stats["four_stars"] += summary[3]
        if mode not in ENDPOINTS:
            stats["matched"] += summary[5]
        # This slice need not be symmetric. Supply the reversed edges so
        # that the right vertex also receives a unique history and label.
        for (a,z), (_,key) in list(plain.items()):
            back = (z, (key[1],key[0],*key[2:]))
            check(plain.setdefault((z,a), back) == back, "reverse identity")
        for r in range(minimum, summary[4]+1):
            keep = core(plain, r)
            if not keep:
                break
            plain = {e: plain[e] for e in keep}
            keys = Counter(key for _, key in plain.values() if allowed(mode,q,key))
            hist["fields", r] += 1
            hist["edges", r] += sum(keys.values())
            for key, n in sorted(keys.items()):
                moments = tuple(8*t+7-q for t in key[:4]) + (key[4]+1,)
                if any(moments):
                    print("nonuniform", q, r, n, key, moments, flush=True)
                    hist["nonuniform_keys", r] += 1
                else:
                    hist["uniform_keys", r] += 1
    check(not stream.readline(), "extra data")
    print(mode, lo, hi, sorted(stats.items()))
    print(sorted(hist.items()))


if __name__ == "__main__":
    run(sys.stdin, sys.argv[1], *map(int, sys.argv[2:]))
