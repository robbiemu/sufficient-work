"""Finite checks for identity.md. Integer scores use scale d."""
import itertools
import math
import random


def chi(t, i):
    return 1 - 2 * ((t & i).bit_count() & 1)


def compatible():
    h, d = 2, 16
    s = [chi(i >> h, i & 3) for i in range(d)]
    groups = {}
    for i in range(1, d):
        groups.setdefault((i >> h, s[i]), []).append(i)
    count = worst = 0
    for images in itertools.product(*(itertools.permutations(v) for v in groups.values())):
        p = [0] * d
        for g, out in zip(groups.values(), images):
            for i, j in zip(g, out):
                p[i] = j
                assert j >> h == i >> h and s[j] == s[i]
                assert chi(i >> h, j & 3) == s[i]
        assert sorted(p) == list(range(d))
        for t in range(d):
            z = sum((d + i) * s[i] * chi(t, p[i]) for i in range(d))
            identity = sum((d + i) * s[i] * chi(t, i) for i in range(d))
            assert abs(z - identity) <= d * 4 and abs(identity) <= 2 * d * 4
            worst = max(worst, abs(z))
        count += 1
    assert count == 384
    assert sum(abs(chi(t, 1) - chi(t, 2)) for t in range(d)) == d
    print("K=4 compatible permutations, largest unscaled peak", count, worst / d)


def cycle_tests():
    rng = random.Random(1036)
    d = 32
    for _ in range(64):
        a = [(d + i) * rng.choice((-1, 1)) for i in range(d)]
        sites = rng.sample(range(1, d), 15)
        cycles = [sites[:2], sites[2:6], sites[6:9], sites[9:]]
        edges = [list(zip(c, c[1:] + c[:1])) for c in cycles]
        deltas = [[sum((a[i] - a[j]) * chi(t, j) for i, j in e)
                   for t in range(d)] for e in edges]
        for e, change in zip(edges, deltas):
            for i, j in e:
                assert sum(z * chi(t, j) for t, z in enumerate(change)) == d * (a[i] - a[j])
                assert sum(map(abs, change)) >= d * abs(a[i] - a[j])
        scores = []
        for bits in range(1 << len(edges)):
            p = list(range(d))
            for u, e in enumerate(edges):
                if bits >> u & 1:
                    for i, j in e:
                        p[i] = j
            assert sorted(p) == list(range(d)) and p[0] == 0
            scores.append([sum(a[i] * chi(t, p[i]) for i in range(d)) for t in range(d)])
        for t, options in enumerate(zip(*scores)):
            assert max(options) - min(options) == sum(abs(z[t]) for z in deltas)
    print("disjoint cycle tests", 64)


def eliminate(vertices, edges, r):
    if len(vertices) < 2:
        return vertices
    v = min(vertices)
    choices = []
    for direction in (edges, [(j, i) for i, j in edges]):
        balls = [{v}]
        for _ in range(r):
            balls.append(balls[-1] | {j for i, j in direction if i in balls[-1] and j in vertices})
        choices.append(balls)
    assert choices[0][-1] & choices[1][-1] == {v}
    balls = min(choices, key=lambda b: len(b[-1]))
    assert len(balls[-1]) * 4 <= 3 * len(vertices)
    q = min(range(r), key=lambda j: len(balls[j + 1]) / len(balls[j]))
    inside, outside = balls[q], vertices - balls[q + 1]
    assert len(balls[q + 1]) ** r <= len(vertices) * len(inside) ** r
    assert not (any(i in inside and j in outside for i, j in edges) and
                any(j in inside and i in outside for i, j in edges))
    return eliminate(inside, edges, r) | eliminate(outside, edges, r)


def is_acyclic(vertices, edges):
    while vertices:
        rest = {j for i, j in edges if i in vertices and j in vertices}
        if rest == vertices:
            return False
        vertices = rest
    return True


def graph_tests():
    n = 65
    edges = [(i, (i + t) % n) for i in range(n) for t in (1, 2)]
    keep = eliminate(set(range(n)), edges, 16)
    assert len(keep) < n and is_acyclic(keep, edges)
    print("girth 33 example, kept", len(keep), "of", n)
    for h in range(1, 9):
        r = 1 << h
        probes = [[1 << b for b in range(h) if not (i >> b & 1)] for i in range(r)]
        for i, p in enumerate(probes):
            row = sum((1 << j) for j in range(r)
                      if all(chi(t, i) == chi(t, j) for t in p))
            assert row.bit_length() == i + 1
        for q in range(h):
            assert sum(len(p) <= q for p in probes) == sum(math.comb(h, j) for j in range(q+1))
        assert sum(map(len, probes)) == h * r // 2
    print("triangular rank saturation for h=1,...,8")


if __name__ == "__main__":
    compatible()
    cycle_tests()
    graph_tests()
