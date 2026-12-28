"""Disclosure-limited pilots and separate evaluation of four endpoints."""
from itertools import combinations
import math

ENDPOINTS = ("top", "order", "direction", "joint")


def order(values):
    if any(not math.isfinite(x) for x in values):
        raise ArithmeticError("nonfinite score")
    return sorted(range(len(values)), key=lambda i: (-values[i], i))


def earlier(values, i, j):
    return (values[i], -i) > (values[j], -j)


def subset_for_cross(head_scores, draws):
    winners = set(order(head_scores)[:16])
    inside = [i for i in draws["order"] if i in winners][:10]
    outside = [i for i in draws["order"] if i not in winners][:22]
    assert len(set(inside + outside)) == 32
    return inside, outside


def rectangle(head_scores, pilot_full, draws):
    inside, outside = subset_for_cross(head_scores, draws)
    assert set(inside + outside) == set(pilot_full)
    crossing = sum(earlier(pilot_full, j, i) for i in inside for j in outside)
    return dict(probes=len(pilot_full), crossings=crossing, approve=crossing <= 1)


def pair_ids(draws):
    assert len(draws["pairs"]) == 16
    return sorted({i for pair in draws["pairs"] for i in pair})


def pairs(pilot_head, pilot_full, draws):
    assert set(pair_ids(draws)) == set(pilot_full) == set(pilot_head)
    bad = sum(earlier(pilot_head, i, j) != earlier(pilot_full, i, j) for i, j in draws["pairs"])
    return dict(probes=len(pilot_full), discordant=bad, approve=bad == 0)


def compare_order(proposal, reference):
    n = len(proposal)
    assert n == len(reference) == 64
    assert sorted(proposal) == sorted(reference) == list(range(n))
    rank = {x: i for i, x in enumerate(reference)}
    inv = sum(rank[i] > rank[j] for i, j in combinations(proposal, 2))
    hit = len(set(proposal[:16]) & set(reference[:16]))
    tau = 1 - 2*inv / math.comb(n, 2)
    return dict(inversions=inv, tau=tau, overlap=hit, recall=hit/16,
                exact_order=(inv == 0), exact_set=(hit == 16),
                scores_at_equal_rank=sum(i == j for i, j in zip(proposal, reference, strict=True)))


def evaluate(h, f, labels, draws, centered):
    assert len(h) == len(f) == 64 and len(labels) == 65
    pin, pout = subset_for_cross(h, draws)
    pilot = {i: f[i] for i in pin+pout}
    pair = pair_ids(draws)
    checks = dict(rectangle=rectangle(h, pilot, draws),
                  pairs=pairs({i: h[i] for i in pair}, {i: f[i] for i in pair}, draws))
    top = compare_order(order(h), order(f))
    label = sorted(range(64), key=lambda i: (labels[i+1] != labels[0], i))
    good = dict(top=top["overlap"] >= 12, order=top["inversions"] <= 504,
                direction=centered is not None and centered >= 0.80)
    good["joint"] = good["top"] and good["direction"]
    return dict(outcomes=good, tests=checks, ranking=top, label_only=compare_order(label, order(f)),
                matching_labels=sum(x == labels[0] for x in labels[1:]))


def authorize(pilots, expected_tasks):
    assert sorted(pilots) == sorted(expected_tasks)
    assert len(set(expected_tasks)) == 26
    return {name: all(pilots[t]["metrics"]["outcomes"][name] for t in expected_tasks)
            for name in ENDPOINTS}
