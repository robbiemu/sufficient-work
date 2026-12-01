#!/usr/bin/env python3
"""Check CPU cutoff decisions and boundary diagnostics on small heads."""

from argparse import Namespace
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import torch
from torch.nn.functional import linear

import replay_tc_t2_dense_precision as dense_precision
import replay_tc_t2_signed_labels as replay
from replay_tc_mean_gradient import diagnostic


def decimals(row):
    return tuple(D.from_float(float(x)) for x in row)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def exact_probabilities(features, weights, bias):
    logits = tuple(dot(features, row) + z for row, z in zip(weights, bias))
    shift = max(logits)
    masses = tuple((z - shift).exp() for z in logits)
    total = sum(masses)
    return tuple(m / total for m in masses)


def signed_probabilities(prob, label):
    return tuple(p - int(i == label) for i, p in enumerate(prob))


def decimal_scores(x, y, v, vy, w, b):
    result = []
    with localcontext() as context:
        context.prec = 90
        weights = [decimals(row) for row in w]
        bias = decimals(b) if b is not None else (D(0),) * len(w)
        vx = [decimals(row) for row in v]
        queries = [
            signed_probabilities(exact_probabilities(vrow, weights, bias), int(label))
            for vrow, label in zip(vx, vy)
        ]
        for row, label in zip(x, y):
            features = decimals(row)
            residual = signed_probabilities(exact_probabilities(features, weights, bias), int(label))
            result.append([
                (dot(features, vrow) + int(b is not None)) * dot(residual, q)
                for vrow, q in zip(vx, queries)
            ])
    return result


@torch.inference_mode()
def audit_intervals(replay):
    w = (((torch.arange(32) * 13) % 17 - 8).float() / 3.9).reshape(8, 4)
    x = torch.tensor([
        [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 0], [-1, 0, 0, 0],
        [7.327, 0.005924, -3.01525, 5.1765], [4.064545, -2.3526, 2.626328, -4.23253],
        [-3.0272, -9.0779, 8.565, 9.7257], [0.0000147, 5.6298, 1.434, -3.811],
        [138.125, 270.63, -17.23257, -1100.75],
    ])
    v = torch.tensor([[1, 1, 0, 0], [-1, 0, 1, 0], [0, -1, 0, 1], [0, 1, 1, 1.]])
    y = torch.tensor([0, 1, 2, 7, 4, 3, 5, 6, 6])
    vy = torch.tensor([0, 1, 4, 7])
    tau = torch.tensor([0., 0., 0.125, 0.], dtype=torch.float64)
    records = []
    for bias in (None, torch.arange(8).float() / 2.7):
        reference = decimal_scores(x, y, v, vy, w, bias)
        w64 = w.double()
        b64 = bias.double() if bias is not None else None
        q64 = linear(v.double(), w64, b64).softmax(1)
        for mode in ("fp32", "fp16", "fp16x3"):
            plan = replay.weight_screen(w, bias, mode)
            plan["full_w_norm"] = replay.maximum_row_norm(w)
            answer, seen, lower, upper, valid, _ = replay.screen(
                x, y, v, vy, q64, tau, w, bias, w64, b64, plan, mode, 4, 2,
            )
            exact_decisions = []
            for i, values in enumerate(reference):
                row = []
                for j, score in enumerate(values):
                    lo = D.from_float(float(lower[i, j]))
                    hi = D.from_float(float(upper[i, j]))
                    accepted = score > D.from_float(float(tau[j]))
                    if valid[i, j]:
                        assert lo <= score <= hi
                    if seen[i, j]:
                        assert bool(answer[i, j]) is accepted
                    row.append(accepted)
                exact_decisions.append(row)
            assert torch.equal(answer, torch.tensor(exact_decisions))
            records.append({
                "mode": mode,
                "with_bias": bias is not None,
                "exact_score_pairs": len(x) * len(v),
                "eligible_pairs": int(valid.sum()),
                "resolved_pairs": int(seen.sum()),
                "fallback_rows": int((~seen.all(1)).sum()),
            })
    return records


@torch.inference_mode()
def audit_fp64_reference(replay):
    w = torch.tensor([[0., 0.], [0., -40.]])
    x = torch.tensor([[1., 0.]])
    v = torch.tensor([[1., 1.]])
    y = vy = torch.tensor([0])
    w64, x64, v64 = w.double(), x.double(), v.double()
    p, q = linear(x64, w64).softmax(1), linear(v64, w64).softmax(1)
    positive_parts = (x64 @ v64.T) * (p @ q.T - p[:, vy] - q[:, y].T + 1)
    direction = q - torch.nn.functional.one_hot(vy, num_classes=2)
    residual_reference = (x64 @ v64.T) * (p @ direction.T - direction[:, y].T)
    exact = decimal_scores(x, y, v, vy, w, None)[0][0]
    assert positive_parts.item() == 0
    assert residual_reference.item() > 0
    assert exact > 0
    plan = replay.weight_screen(w, None, "fp32")
    plan["full_w_norm"] = replay.maximum_row_norm(w)
    result, seen, lower, upper, valid, _ = replay.screen(
        x, y, v, vy, q, torch.zeros(1, dtype=torch.float64), w, None,
        w64, None, plan, "fp32", 1, 1,
    )
    assert valid.item()
    grouped_reference = float(replay.full_scores(x64, w64, None, y, q, vy, v64)[0, 0])
    assert abs(D.from_float(grouped_reference) - exact) <= exact * D('1e-14')
    assert result.item()
    if not seen.item():
        assert lower.item() < 0 < upper.item()
    return {
        "same_label_under_saturation": {
            "exact": str(exact),
            "three_sum_fp64": positive_parts.item(),
            "residual_form_fp64": residual_reference.item(),
            "label_separated_fp64": grouped_reference,
            "early": seen.item(),
            "returned": result.item(),
        },
    }


@torch.inference_mode()
def audit_old_boxes():
    from replay_tc_t2_integer import interval_from_logits

    records = []
    r0 = 149 * 0.6931471805599453 / 2 + 1e-5
    for name, center, rad, probability, label, shift, cutoff, true_score in (
        ("common_shift", [2.0 ** 30] * 2, [1., 1.], [0.5, 0.5], 0, -0.5, 0.25, 0.2),
        ("underflow", [-r0, -200 * 0.6931471805599453, -151 * 0.6931471805599453],
         [r0, 1e-5, 1e-5], [0., 0., 1.], 1, 0., 0.1, 0.2),
    ):
        yes, seen, lower, upper = interval_from_logits(
            torch.tensor([center]), torch.tensor([rad]), torch.tensor([probability]),
            torch.tensor([label]), torch.ones(1, 1), torch.tensor([[shift]]), torch.tensor([cutoff]),
        )
        assert seen.item() and yes.item() != (true_score > cutoff)
        records.append({
            "case": name, "lower": lower.item(), "upper": upper.item(), "old_accepts": yes.item(),
        })
    return records


@torch.inference_mode()
def audit_cpu_fp16_dense_guard():
    w = torch.tensor([[1024., 0.], [1024., 0.25]])
    x = torch.tensor([[1., 1.]])
    v = torch.tensor([[1., 0.]])
    y = vy = torch.tensor([0])
    cutoff = 0.53
    exact = decimal_scores(x, y, v, vy, w, None)[0][0]
    assert exact > D.from_float(cutoff)
    logits = dense_precision.low_logits(x.half(), w.half(), None)
    assert logits.dtype == torch.float32
    assert torch.equal(logits, torch.tensor([[1024., 1024.25]]))

    with TemporaryDirectory() as temp:
        trace, reference = Path(temp) / "head.npz", Path(temp) / "cutoffs.jsonl"
        np.savez(trace, W=w.numpy(), candidate_h=x.numpy(), candidate_labels=y.numpy(),
                 validation_h=v.numpy(), validation_labels=vy.numpy())
        reference.write_text(json.dumps(dict(method="dense", q=1, offset=0, cut="review",
                                             query_ids=[0], thresholds=[cutoff])) + "\n")
        output = StringIO()
        with redirect_stdout(output):
            dense_precision.run(Namespace(trace=trace, reference=reference, device="cpu", queries=[1],
                                          offsets=[0], batches=[1], repeats=1, mean_reference=False))
    result = next(row for row in map(json.loads, output.getvalue().splitlines())
                  if row.get("method") == "fp16_bound_1")
    assert result["accepted"] == result["accepted_fp64"] == [1]
    assert result["early_fp64_disagreements"] == result["fallback_rows"] == 0
    return dict(exact_score=str(exact), cutoff=cutoff, logits=logits[0].tolist(),
                **{key: result[key] for key in ("accepted", "accepted_fp64",
                                                  "early_fp64_disagreements", "fallback_rows")})


@torch.inference_mode()
def audit_mean_support_endpoints():
    # The first row has exact support [0, 1] with an unattainable lower endpoint.
    # The second row has a zero feature product and a singleton score of zero.
    cuts = {"lower": 0.0, "interior": 0.5, "upper": 1.0}
    score, records = diagnostic(torch.zeros((2, 1)), None, torch.tensor([[1.], [0.]]),
                                torch.tensor([0, 0]), torch.ones((1, 1)), torch.tensor([0]),
                                torch.tensor([0]), torch.tensor([1]), cuts)
    assert score.tolist() == [0.5, 0.0]
    counts = {row["method"]: row["ideal_pending"] for row in records}
    assert counts["exact_support"] == {"lower": 0, "interior": 1, "upper": 0}
    for name in ("independent", "combined", "grouped"):
        assert counts[name] == {"lower": 1, "interior": 1, "upper": 0}
    return dict(score=score.tolist(), ideal_pending=counts)


def main():
    torch.set_num_threads(1)
    torch.set_float32_matmul_precision("highest")
    output = {
        "torch": torch.__version__,
        "intervals": audit_intervals(replay),
        "FP64_targets": audit_fp64_reference(replay),
        "old_boxes": audit_old_boxes(),
        "cpu_fp16_dense_guard": audit_cpu_fp16_dense_guard(),
        "mean_support_endpoints": audit_mean_support_endpoints(),
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
