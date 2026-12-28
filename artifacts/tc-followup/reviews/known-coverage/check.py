"""Reconstruct the saved orders, count exact subset mass and audit both routes."""

import csv
import gzip
import importlib.util
import json
import subprocess
import sys
from collections import defaultdict
from fractions import Fraction
from functools import cmp_to_key
from hashlib import sha256
from itertools import combinations, pairwise
from math import comb, copysign, prod, sqrt
from pathlib import Path

from classifier import check_classifier


HERE = Path(__file__).resolve().parent
X = HERE.parents[1]
ROOT = HERE.parents[3]
BANK = X / "selection"
COVERAGE = X / "probes/known-coverage"
LOWER = X / "reviews/known-lower"


def verify_sources():
    pinned = {
        COVERAGE: "2e59f285ce2a1a657bea842cffe810d00afbb32120dd8710e36440ea27784a54",
        LOWER: "2ca1cb37b506cbd0714981dfd1bc4ce8535e2a45e4eec33a96ef319b49f4976f",
    }
    for directory, expected in pinned.items():
        assert sha256((directory / "SHA256SUMS").read_bytes()).hexdigest() == expected
    directories = [COVERAGE, LOWER, X / "probes/known-lower", X / "probes/known-order"]
    jobs = [(d / "SHA256SUMS", d) for d in directories]
    jobs += [(d / "inputs.sha256", ROOT) for d in directories[:3] + [X / "cutoff", X / "query-orientations"]]
    entries = 0
    for manifest, base in jobs:
        for line in manifest.read_text().splitlines():
            expected, name = line.split(maxsplit=1)
            assert sha256((base / name).read_bytes()).hexdigest() == expected, name
            entries += 1
    print("Pinned manifests and source entries verified", entries)

    for base in (COVERAGE / "check", LOWER / "check", X / "probes/same_function"):
        reply = subprocess.check_output([sys.executable, "-B", str(base.with_suffix(".py"))], cwd=ROOT)
        assert reply == base.with_suffix(".txt").read_bytes(), base
    subprocess.run([sys.executable, "-B", str(X / "probes/known-lower/check.py")],
                   check=True, cwd=ROOT, stdout=subprocess.DEVNULL)
    print("Three original transcripts reproduced byte for byte and the cap-13 census passed")


def enrolled():
    for family in ("challenge", "easy", "hellaswag", "openbook"):
        for j in range(8):
            for loss in ("letter", "text"):
                task = f"{family}{j}-{loss}"
                yield "primary", task, BANK / "grams" / f"{task}.json.gz", None
    for model in ("70", "160"):
        for family in ("common", "quartz", "wiki", "program"):
            for j in range(4):
                task = f"{model}-{family}{j}"
                deep = BANK / "depth" / f"{task}.json.gz" if j else None
                yield "paired" if j else "extra", task, BANK / "transfer" / f"{task}.json.gz", deep
        for family in ("bool", "math", "extract", "same"):
            task = f"{model}-{family}"
            yield "paired", task, BANK / "fresh" / f"{task}-reference-reference.json.gz", BANK / "depth" / f"{task}.json.gz"


def unpack(file):
    with gzip.open(file, "rt") as stream:
        return json.load(stream)


def integer_gram(packed):
    assert len(packed) == comb(69, 2)
    result = []
    for value in packed:
        num, den = value.as_integer_ratio()
        shift = 256 - (den.bit_length() - 1)
        assert shift >= 0
        result.append(num << shift)
    return result


def index(i, j):
    i, j = min(i, j), max(i, j)
    return 68*i - i*(i-1)//2 + j-i


def add(*grams):
    return list(map(sum, zip(*grams, strict=True)))


def views(path, deep):
    raw = unpack(path)
    assert raw["ids"] == list(range(68))
    groups = dict(zip(raw["groups"], map(integer_gram, raw["grams"]), strict=True))
    layers = sum(name.startswith("attn") for name in groups)
    assert set(groups) == {"head", "embedding", "final"} | {
        f"{part}{i}" for part in ("mlp", "attn") for i in range(layers)}
    full = add(*groups.values())
    head = groups["head"]
    yield "head", layers, 0, head, full
    used = head
    q = index(64, 64)
    for depth in range(layers):
        if 10*used[q] >= 9*full[q]:
            yield "suffix", layers, depth, used, full
            break
        layer = layers-1-depth
        extras = [groups["final"]] if depth == 0 else []
        used = add(used, groups[f"attn{layer}"], groups[f"mlp{layer}"], *extras)
    else:
        raise AssertionError("Archive contains a full-depth suffix")
    if deep:
        raw = unpack(deep)
        assert len(raw["grams"]) == layers
        idx = raw["names"].index("key")
        keys = [integer_gram(layer[idx]) for layer in raw["grams"]]
        yield "key", layers, layers, add(head, *keys), full


def order(g):
    dots = [g[index(i, 64)] for i in range(64)]
    norms = [g[index(i, i)] for i in range(64)]
    assert min(norms) > 0 and g[index(64, 64)] > 0

    def compare(i, j):
        if (dots[i] >= 0) != (dots[j] >= 0):
            return -1 if dots[i] >= 0 else 1
        margin = dots[i]**2*norms[j] - dots[j]**2*norms[i]
        if dots[i] < 0:
            margin = -margin
        return (margin < 0) - (margin > 0)

    ids = sorted(range(64), key=cmp_to_key(compare))
    assert all(compare(i, j) == -1 for i, j in pairwise(ids))
    return ids


def centered_cosine(g, first, second):
    a = [3 if i in first[:16] else -1 for i in range(64)]
    b = [3 if i in second[:16] else -1 for i in range(64)]

    def form(v, w):
        return sum(v[i]*g[index(i, j)]*w[j] for i in range(64) for j in range(64))

    cross = form(a, b)
    return copysign(sqrt(Fraction(cross**2, form(a, a)*form(b, b))), cross)


def count(order_ranks, weights, cap, split=False):
    # Tree t stores mass of length-t prefixes by their last reference rank.
    size = len(order_ranks)
    trees = [[0]*(size+1) for _ in range(cap+1)]

    def prefix(tree, end):
        value = 0
        while end > 0:
            value += tree[end]
            end -= end & -end
        return value

    for pos, (r, w) in enumerate(zip(order_ranks, weights, strict=True)):
        for t in range(min(pos+1, cap), 0, -1):
            if split and (t <= cap//2) != (pos < size//2):
                continue
            value = w*(1 if t == 1 else prefix(trees[t-1], r))
            i = r+1
            while i <= size:
                trees[t][i] += value
                i += i & -i
    return prefix(trees[cap], size)


def denominators():
    # Finite q-binomial product for the elementary symmetric sum of seven geometric weights.
    q = Fraction(513, 500)
    one_half = 500**(31*7)*q**comb(7, 2)*prod((q**(32-i)-1)/(q**(i+1)-1) for i in range(7))
    assert one_half.denominator == 1
    return {14: int(one_half)**2, 17: comb(64, 17)}


def controls():
    ranks = [4, 1, 5, 0, 3, 7, 2, 6]
    weights = [2, 3, 5, 7, 11, 13, 17, 19]
    for split in (False, True):
        for t in (2, 4, 6, 8):
            def eligible(s):
                return (not split or sum(i < 4 for i in s) == t//2) and all(ranks[i] < ranks[j] for i, j in pairwise(s))
            exact = sum(prod(weights[i] for i in s) for s in combinations(range(8), t) if eligible(s))
            assert count(ranks, weights, t, split) == exact


def collect():
    # Comparison to the source is made after reconstructing each order from the raw packed triangles.
    spec = importlib.util.spec_from_file_location("source_coverage", COVERAGE / "check.py")
    src = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(src)
    reference = {(task, p, cap): (l, d, m, a) for p, task, l, d, m, cap, a in src.observations()}
    assert len(reference) == 480
    with (X / "query-orientations/prices.csv").open() as f:
        prior = {(z["group"], z["task"], z["method"]): z for z in csv.DictReader(f) if z["query"] == "1"}
    assert len(prior) == 240

    half = [513**i * 500**(31-i) for i in range(32)]
    weights = {14: half[::-1] + half, 17: [1]*64}
    den = denominators()
    assert den == src.DEN
    for cap, total in den.items():
        ordered = list(range(64))
        assert count(ordered, weights[cap], cap, cap == 14) == total
        assert count(ordered[::-1], weights[cap], cap, cap == 14) == 0
    boundary = list(reversed(range(32))) + list(range(32, 64))
    assert comb(32, 2) == 496 and 1 - Fraction(2*496, 2016) == Fraction(32, 63)
    assert count(boundary, weights[14], 14, True) == 0
    uniform = comb(32, 17) + 32*comb(32, 16)
    assert count(boundary, weights[17], 17) == uniform > 0
    print("First half reversed gives Kendall 32/63, weighted release 0 and uniform release", Fraction(uniform, den[17]))
    transposition = list(range(64))
    transposition[31:33] = [32, 31]
    ratio = Fraction(513, 500)
    center_inclusion = (ratio**7-1)/(ratio**32-1)
    assert count(transposition, weights[14], 14, True) == den[14]*(1-center_inclusion**2)
    assert count(transposition, weights[17], 17) == den[17]-comb(62, 15)
    results = defaultdict(list)
    for group, task, path, deep in enrolled():
        for method, length, depth, partial, whole in views(path, deep):
            f, h = order(whole), order(partial)
            inv = {row: pos for pos, row in enumerate(f)}
            ranks = [inv[row] for row in h]
            m = sum(i > j for i, j in combinations(ranks, 2))
            z = prior.pop((group, task, method))
            assert (length, depth, m, len(set(f[:16]) & set(h[:16]))) == tuple(int(z[k]) for k in ("blocks", "depth", "disc", "hits"))
            assert f"{centered_cosine(whole, f, h):.9f}" == z["cosine"]
            for cap, total in den.items():
                value = count(ranks, weights[cap], cap, cap == 14)
                assert (length, depth, m, value) == reference.pop((task, method, cap))
                probability = Fraction(value, total)
                assert 0 <= probability <= 1 and (m < 505 or probability <= Fraction(1, 20))
                results[method, cap].append((task, length, depth, m, probability))
    assert not prior and not reference
    return results


def summarize(results):
    text = (COVERAGE / "check.txt").read_text().splitlines()

    def fmt(x):
        return f"{float(x):.10g}"

    for method in ("head", "suffix", "key"):
        for cap in (14, 17):
            rows = results[method, cap]
            n = len(rows)
            good = [r for r in rows if r[3] <= 504]
            bad = [r for r in rows if r[3] >= 505]
            positives = sum(p > 0 for *_, p in rows)
            approval = sum(p for *_, p in rows)
            wrong = sum(p for *_, p in bad)
            assert n == len({r[0] for r in rows}) == (32 if method == "key" else 104)
            header = f"{method} {cap} n, perfect, good {n} {sum(r[3] == 0 for r in rows)} {len(good)}"
            assert header in text
            start = text.index(header)
            assert text[start+1].split()[-4:] == list(map(fmt, (approval, approval/n, wrong, wrong/approval)))
            for j, (label, subset) in enumerate((("all", rows), ("good", good), ("bad", bad)), 2):
                if subset:
                    task, _, _, m, best = max(subset, key=lambda r: r[-1])
                    assert text[start+j].split()[-5:] == [str(sum(r[-1] > 0 for r in subset)), str(len(subset)), fmt(best), task, str(m)]
                else:
                    assert text[start+j].strip() == label + " none"

            initial = n*cap
            added = sum((1-p)*(64-cap) for *_, p in rows)
            query = sum(l for _, l, *_ in rows)
            direct = 64*query
            proxy = sum(64*d for _, _, d, _, _ in rows)
            continued = sum((1-p)*64*l + p*(64*d+cap*(l-d)) for _, l, d, _, p in rows)
            restarted = sum((1-p)*64*(d+l) + p*(64*d+cap*l) for _, l, d, _, p in rows)
            assert text[start+5].split()[-3:] == [str(initial), fmt(added), fmt(initial+added)]
            assert text[start+6].split()[-5:] == [str(query), str(direct), str(proxy), fmt(continued), fmt(restarted)]
            print(method, cap, "good positive expected wrong", len(good), positives, fmt(approval), fmt(wrong))
            print("  probes added query proxy continued restarted direct", initial, fmt(added), query, proxy, fmt(continued), fmt(restarted), direct)


if __name__ == "__main__":
    assert __debug__
    verify_sources()
    controls()
    summarize(collect())
    print("Reconstructed 240 orders with archived depths, inversions, hits and centered cosines. All 480 exact masses agreed.")
    check_classifier()
