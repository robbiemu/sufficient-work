#!/usr/bin/env python3
"""Exact shared-network ranking witness, with optional independent PyTorch autodiff."""

import argparse
import itertools
import json
import math
from dataclasses import dataclass
from fractions import Fraction as F


# A pair (c, d) represents c + d*(log 2)^2.
LOG2_SQ_BOUNDS = (F(4, 9), F(9, 16))
READOUT = (F(1, 8), F(1, 8))


def inner(left, right):
    return sum((x * y for x, y in zip(left, right, strict=True)), F(0))


def mean(vectors):
    return tuple(sum(column) / len(vectors) for column in zip(*vectors, strict=True))


def subtract(left, right):
    return tuple(x - y for x, y in zip(left, right, strict=True))


def interval(value):
    constant, coefficient = value
    return tuple(sorted(constant + coefficient * t for t in LOG2_SQ_BOUNDS))


def evaluate(value):
    return float(value[0]) + float(value[1]) * math.log(2) ** 2


@dataclass
class Row:
    x: tuple
    hidden: tuple
    feature: F
    p: F
    head: tuple
    body: tuple  # Divide the actual body gradient by log 2.

    def score(self, other):
        return inner(self.head, other.head), inner(self.body, other.body)


def build(copies, sign):
    specs = ([(4, sign * F(33, 4))] * copies +
             [(3, -sign * F(45, 4))] * copies + [(5, F(35, 2)), (6, F(21))])
    inputs = [tuple(F(i == 0 or i == j + 1) for i in range(len(specs) + 1))
              for j in range(len(specs))]
    columns = [(F(1), F(1))] + [(4 * h - 1 + q, 4 * h - 1 - q) for h, q in specs]
    weights = tuple(zip(*columns, strict=True))
    rows = []
    for x, (expected_feature, _) in zip(inputs, specs, strict=True):
        hidden = tuple(inner(w, x) for w in weights)
        assert min(hidden) > 0
        feature = inner(READOUT, hidden)
        assert feature == expected_feature
        # Class one has log odds (feature - 7) log 2 relative to true class zero.
        p = F(1, 1 + 2 ** (7 - expected_feature))
        assert 0 < p < F(1, 2)
        head = (-p * feature, p * feature, -p, p)
        body = tuple(p * z for z in hidden) + tuple(p * a * t for a in READOUT for t in x)
        rows.append(Row(x, hidden, feature, p, head, body))
    return weights, rows


def gram(rows):
    return [[left.score(right) for right in rows] for left in rows]


def cosine_order(scores, norm_squares):
    """Compare positive normalized scores without rounded square roots."""
    score_intervals = [interval(s) for s in scores]
    norm_intervals = [interval(n) for n in norm_squares]
    assert min(s[0] for s in score_intervals) > 0
    lower = (score_intervals[0][0] ** 2 * norm_intervals[1][0] -
             score_intervals[1][1] ** 2 * norm_intervals[0][1])
    upper = (score_intervals[0][1] ** 2 * norm_intervals[1][1] -
             score_intervals[1][0] ** 2 * norm_intervals[0][0])
    if lower > 0:
        return 1
    if upper < 0:
        return -1
    raise AssertionError("rational cosine interval is inconclusive")


def exact(copies):
    models = [build(copies, s) for s in [1, -1]]
    (b_plus, plus), (b_minus, minus) = models
    assert [[inner(x, y) for y in b_plus] for x in b_plus] == [
        [inner(x, y) for y in b_minus] for x in b_minus]
    for first, second in zip(plus, minus, strict=True):
        assert (first.x, first.feature, first.p, first.head) == (
            second.x, second.feature, second.p, second.head)
        assert sorted(first.hidden) == sorted(second.hidden)

    n_train = 2 * copies
    assert gram(plus[:n_train]) == gram(minus[:n_train])
    assert gram(plus[n_train:]) == gram(minus[n_train:])
    # At a new input the two networks have genuinely different output functions.
    new_x = subtract(plus[0].x, plus[n_train].x)
    new_outputs = [inner(READOUT, tuple(max(0, inner(w, new_x)) for w in weights))
                   for weights, _ in models]
    assert new_outputs == [F(21, 32), F(87, 32)]

    results = []
    for sign, (_, rows) in zip([1, -1], models, strict=True):
        val = rows[n_train:]
        scores = [mean([r.score(v) for v in val]) for r in rows[:n_train]]
        types = (0, copies)
        for i in range(n_train):
            assert scores[i] == scores[0 if i < copies else copies]
        representatives = [scores[i] for i in types]
        norm_squares = [rows[i].score(rows[i]) for i in types]
        gap = subtract(*representatives)
        assert gap == (F(1909, 2295), F(270229 if sign == 1 else -34061, 9180))
        assert (interval(gap)[0] > 0 if sign == 1 else interval(gap)[1] < 0)
        assert cosine_order([(s[0], 0) for s in representatives],
                            [(z[0], 0) for z in norm_squares]) == 1
        assert cosine_order(representatives, norm_squares) == sign

        # Revealing all body coordinates except the antisymmetric A direction
        # leaves a rank-one unknown. The two completions attain opposite endpoints.
        def anti_vector(row):
            return (row.body[0] - row.body[1]) / 2  # coordinate along (1,-1)
        anti_gap = (2 * (anti_vector(rows[0]) - anti_vector(rows[copies])) *
                    sum(anti_vector(r) for r in val) / len(val))
        midpoint_body = (F(270229, 9180) + F(-34061, 9180)) / 2
        radius_body = (F(270229, 9180) - F(-34061, 9180)) / 2
        assert gap[1] - anti_gap == midpoint_body
        assert anti_gap == sign * radius_body

        # Any centered population batch statistic with independent samples has
        # numerator equal to the dot product of the centered selected-set means.
        high = mean([r.head + r.body for r in rows[:copies]])
        low = mean([r.head + r.body for r in rows[copies:n_train]])
        center = mean([high, low])
        h_center = subtract(high, center)
        f_center = subtract(high if sign == 1 else low, center)
        numerator = (inner(h_center[:4], f_center[:4]), inner(h_center[4:], f_center[4:]))
        assert all(s * sign >= 0 for s in numerator) and any(numerator)
        results.append({
            "world": sign, "head_gap": str(gap[0]), "full_gap_log2_squared_coefficient": str(gap[1]),
            "full_dot_gap": evaluate(gap), "head_cosine_order": "H>L",
            "full_cosine_order": "H>L" if sign == 1 else "L>H",
            "centered_population_batch_statistic_sign": sign,
            "off_support_feature": str(new_outputs[0 if sign == 1 else 1]),
        })
    return results


def autodiff(copies, device):
    import torch

    dtype = torch.float64
    def tensor(data, trainable=False):
        return torch.tensor(data, dtype=dtype, device=device, requires_grad=trainable)

    records = []
    for sign in (1, -1):
        weights, rows = build(copies, sign)
        weight_b = tensor([[float(z) for z in line] for line in weights], True)
        weight_a = tensor([[float(z) for z in READOUT]], True)
        weight_w = tensor([[-math.log(2) / 2], [math.log(2) / 2]], True)
        bias = tensor([7 * math.log(2) / 2, -7 * math.log(2) / 2], True)
        inputs = tensor([[float(z) for z in r.x] for r in rows])
        output = (inputs @ weight_b.T).relu() @ weight_a.T @ weight_w.T + bias
        losses = -output.log_softmax(dim=1)[:, 0]
        heads, fulls = [], []
        for i, loss in enumerate(losses):
            grads = torch.autograd.grad(loss, (weight_w, bias, weight_a, weight_b),
                                        retain_graph=i + 1 < len(rows))
            vector = torch.cat([p.reshape(-1) for p in grads])
            expected = tensor([float(v) for v in rows[i].head] +
                              [math.log(2) * float(v) for v in rows[i].body])
            torch.testing.assert_close(vector, expected, rtol=1e-12, atol=1e-12)
            heads.append(vector[:4])
            fulls.append(vector)
        head, full = torch.stack(heads), torch.stack(fulls)
        n = 2 * copies
        records.append(full)
        for name, gradients, expected in [("head", head, 1), ("full", full, sign)]:
            scores = gradients[:n] @ gradients[n:].mean(dim=0)
            cosine = scores / gradients[:n].norm(dim=1) / gradients[n:].mean(dim=0).norm()
            for calculated in (scores, cosine):
                separation = (calculated[:copies].min() - calculated[copies:].max()
                              if expected == 1 else calculated[copies:].min() - calculated[:copies].max())
                assert separation.item() > 0, name
    for selection in (slice(0, 2 * copies), slice(2 * copies, None)):
        left, right = [x[selection] for x in records]
        torch.testing.assert_close(left @ left.T, right @ right.T, rtol=1e-12, atol=1e-12)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--copies", type=int, default=3, help="number of distinct examples per candidate group")
    parser.add_argument("--torch", action="store_true", help="also check the raw model with PyTorch autograd")
    parser.add_argument("--device", default="cpu", help="device for --torch")
    args = parser.parse_args()
    if args.copies < 1:
        parser.error("--copies must be positive")
    results = exact(args.copies)
    if args.torch:
        autodiff(args.copies, args.device)
    print(json.dumps({"candidates_per_group": args.copies, "torch_autograd": args.torch,
                      "worlds": results}, indent=2))


if __name__ == "__main__":
    main()
