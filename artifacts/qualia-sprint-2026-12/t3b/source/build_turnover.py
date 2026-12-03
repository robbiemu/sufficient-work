#!/usr/bin/env python3
"""Generate a sequential, public Digits T3b ranking workload and CPU reference."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import torch

import build_fixture as table
import replay_tc_t3_drift as drift
import replay_tc_t3_trained_width as trained


refresh, stock = table.refresh, table.stock
ACTIVE = 384
PANEL = 128
STRIDE = 17
QUERIES_PER_CHECKPOINT = 10
STEPS = (0, *trained.CHECKPOINT_STEPS)


def select(part, indices):
    rows = torch.as_tensor(indices, dtype=torch.int64)
    return tuple(tensor.index_select(0, rows) for tensor in part)


def stable(scores):
    if not torch.isfinite(scores).all():
        raise ArithmeticError("nonfinite reference scores")
    return stock.topk.top_index(scores, len(scores)).numpy()


def audit_query(double_model, float_model, source, validation, active, panel, epoch_control):
    pool32, val32 = select(source, active), select(validation, panel)
    pool64, val64 = (stock.cosine.moved(part, "cpu", torch.float64) for part in (pool32, val32))
    direction, norm = stock.cosine.validation_direction(double_model, val64)
    if not torch.isfinite(norm) or float(norm) <= 0:
        raise ArithmeticError("invalid validation gradient norm")
    prepared = stock.fused.fused_prepare(double_model, pool64)
    scores, dots, squared = stock.fused.fused_reverse_scores(double_model[0], direction, prepared)
    order = stable(scores)

    jvp = stock.cosine.forward_jvp(double_model, direction, pool64)
    energy = stock.t3.full_squared_norms(double_model[0], jvp.forward)
    jvp_scores = stock.cosine.cosine_score(jvp.dots, energy)
    error = float((jvp_scores - scores).abs().amax())
    if not np.array_equal(stable(jvp_scores)[:refresh.K], order[:refresh.K]) or error > 2e-10:
        raise ArithmeticError("independent JVP ranking failed the CPU FP64 reference")

    explicit = None
    if epoch_control:
        mean = stock.topk.mean_model_direction(double_model, *val64)
        mean_error = max(float((a * norm - b).abs().amax())
                         for x, y in zip(direction, mean, strict=True) for a, b in zip(x, y, strict=True))
        ids = order[:refresh.K + 2].copy()
        head, body = stock.topk.gradients(double_model, *select(pool64, ids))
        head_direction = torch.cat([group[-1].flatten() for group in direction])
        body_direction = torch.cat([x.flatten() for group in direction for x in group[:-1]])
        explicit_scores = stock.cosine.cosine_score(head @ head_direction + body @ body_direction,
                                                    head.square().sum(1) + body.square().sum(1))
        candidate_error = float((explicit_scores - scores[ids]).abs().amax())
        if max(candidate_error, mean_error) > 2e-10:
            raise ArithmeticError("explicit autograd disagreed with the native FP64 reference")
        explicit = dict(rows=len(ids), max_score_error=candidate_error, max_mean_error=mean_error)

    direction32, _ = stock.cosine.validation_direction(float_model, val32)
    prepared32 = stock.fused.fused_prepare(float_model, pool32)
    float_scores = stock.fused.fused_reverse_scores(float_model[0], direction32, prepared32)[0]
    return order, scores.numpy(), stable(float_scores)[:refresh.K], error, explicit


def build(digits):
    public = digits.read_bytes()
    if sha256(public).hexdigest() != stock.t3.DIGITS_SHA256:
        raise ValueError("expected the pinned public Digits archive")
    data = np.loadtxt(digits, delimiter=",")
    anchor, (train, validation, source), split_hashes, fit_seconds = trained.fixture(data, refresh.SEED, refresh.WIDTH)
    if tuple(split_hashes) != refresh.SPLITS or drift.digest((*anchor[0], *anchor[1])) != refresh.CHECKPOINT:
        raise ArithmeticError("archived training anchor or split changed")
    ids = np.split(np.random.default_rng(refresh.SEED).permutation(len(data)), (900, 1200))
    val_order, source_order = (np.argsort(part, kind="stable") for part in ids[1:])
    validation, source = select(validation, val_order), select(source, source_order)
    original_validation, original_source = ids[1][val_order], ids[2][source_order]
    if len(source[0]) != 597 or len(validation[0]) != 300 or len(STEPS) != 4:
        raise ValueError("the eligible public cohorts changed")

    tick = perf_counter()
    continuation = list(drift.continuation(anchor, train, STEPS[1:], trained.LEARNING_RATE, False))
    continuation_ms = (perf_counter() - tick) * 1000
    if tuple(step for step, _ in continuation) != STEPS[1:]:
        raise ArithmeticError("checkpoint continuation changed its schedule")
    models = (anchor, *(p for _, p in continuation))
    fp32 = [drift.snapshot(m, "cpu", torch.float32) for m in models]
    fp64 = [drift.snapshot(m, "cpu", torch.float64) for m in fp32]
    source64, validation64 = (stock.cosine.moved(part, "cpu", torch.float64) for part in (source, validation))

    tape, panels, maps, winners = [], [], [], []
    lows, highs, pad, records = [], [], [], []
    active = np.arange(ACTIVE, dtype=np.int64)
    next_source = ACTIVE
    previous = np.empty(0, dtype=np.int64)
    for epoch, (m32, m64) in enumerate(zip(fp32, fp64, strict=True)):
        start = perf_counter()
        box, min_norm, _, _ = table.real_table(m64, source64, validation64)
        bound = table.endpoint_pad(box, len(validation[0]), PANEL)
        table_ms = (perf_counter() - start) * 1000
        lows.append(box.lo)
        highs.append(box.hi)
        pad.append(bound)
        records.append(dict(step=STEPS[epoch], checkpoint_sha256=drift.digest((*m32[0], *m32[1])),
                            build_ms=table_ms, min_norm_lower=min_norm,
                            endpoint_bytes=box.lo.nbytes + box.hi.nbytes, pad=float(bound),
                            health=trained.health(m64, validation64)))
        for q in range(QUERIES_PER_CHECKPOINT):
            index = len(tape)
            if len(active) != ACTIVE or len(set(active)) != ACTIVE:
                raise ArithmeticError("candidate map is not injective")
            panel = (STRIDE * index + np.arange(PANEL, dtype=np.int64)) % len(validation[0])
            if len(set(panel)) != PANEL:
                raise ArithmeticError("validation window reused a row within a query")
            order, score, fp32_order, jvp_error, explicit = audit_query(m64, m32, source, validation,
                                                                      active, panel, q == 0)
            good = order[:refresh.K]
            counts = np.bincount(panel, minlength=len(validation[0])).reshape(1, -1).astype(np.float64)
            sums = table.sum_boxes(box, counts, bound)
            guessed, adjacent, cutoff = table.proposal_and_gap(sums.lo[active, 0], sums.hi[active, 0])
            accepted = min(adjacent, cutoff) > 0
            matches = bool(np.array_equal(good, guessed))
            next_ids = np.arange(next_source, next_source + refresh.K, dtype=np.int64)
            if next_ids[-1] >= len(source[0]):
                raise ArithmeticError("candidate arrivals exhausted")
            if np.intersect1d(next_ids, active).size:
                raise ArithmeticError("a candidate arrived twice")
            tape.append(dict(query=index, checkpoint=epoch, step=STEPS[epoch],
                             validation_rows=original_validation[panel].tolist(),
                             active_source_rows=original_source[active].tolist(),
                             active_changes_from_prior=int(np.count_nonzero(previous != active)) if len(previous) else 0,
                             winner_slots=good.tolist(), winner_source_rows=original_source[active[good]].tolist(),
                             native_top6_cosines=score[order[:refresh.K+1]].tolist(),
                             native_fifth_sixth_gap=float(score[order[refresh.K-1]] - score[order[refresh.K]]),
                             table_guard_accepted=accepted, table_proposal_matches_native=matches,
                             table_adjacent_gap=adjacent, table_cutoff_gap=cutoff,
                             stock_cpu_fp32_matches_native=bool(np.array_equal(good, fp32_order)),
                             independent_jvp_max_abs_score_error=jvp_error, explicit_autograd=explicit,
                             incoming_source_rows=original_source[next_ids].tolist()))
            panels.append(panel)
            maps.append(active.copy())
            winners.append(good)
            previous = active.copy()
            active[good] = next_ids
            next_source += refresh.K

    arrays = {f"{name}_{l}": np.stack([m[group][l].numpy() for m in fp32])
              for group, name in enumerate(("weight", "bias")) for l in range(len(fp32[0][group]))}
    arrays.update(source_features=source[0].numpy(), source_labels=source[1].numpy(),
                  validation_features=validation[0].numpy(), validation_labels=validation[1].numpy(),
                  source_example_ids=original_source, validation_example_ids=original_validation,
                  panel_rows=np.stack(panels), state_maps=np.stack(maps), winner_slots=np.stack(winners),
                  checkpoint_index=np.repeat(np.arange(len(STEPS), dtype=np.int64), QUERIES_PER_CHECKPOINT),
                  table_lo=np.stack(lows), table_hi=np.stack(highs), table_pad=np.asarray(pad))
    guard_refusals = sum(not x["table_guard_accepted"] for x in tape)
    certified_native_errors = sum(x["table_guard_accepted"] and not x["table_proposal_matches_native"] for x in tape)
    report = dict(digits_sha256=sha256(public).hexdigest(), split_sha256=split_hashes,
                  width=refresh.WIDTH, seed=refresh.SEED, active=ACTIVE, panel=PANEL, stride=STRIDE,
                  anchor_fit_ms=fit_seconds*1000, continuation_ms=continuation_ms,
                  checkpoints=records, queries=len(tape), physical_replacements=(len(tape)-1)*refresh.K,
                  unforced_guard_refusals=guard_refusals, table_native_disagreements_on_accept=certified_native_errors,
                  fp32_native_disagreements=sum(not x["stock_cpu_fp32_matches_native"] for x in tape),
                  native_min_fifth_sixth_gap=min(x["native_fifth_sixth_gap"] for x in tape),
                  independent_jvp_max_abs_score_error=max(x["independent_jvp_max_abs_score_error"] for x in tape),
                  explicit_autograd_queries=sum(x["explicit_autograd"] is not None for x in tape),
                  implementation_sha256={Path(m.__file__).name: sha256(Path(m.__file__).read_bytes()).hexdigest()
                                         for m in (table, table.directed, stock, stock.cosine, stock.topk,
                                                   stock.fused, trained, drift)},
                  torch=torch.__version__, numpy=np.__version__)
    return arrays, tape, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    args = parser.parse_args()
    args.out.mkdir()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    arrays, tape, report = build(args.digits)
    np.savez_compressed(args.out / "turnover-arrays.npz", **arrays)
    (args.out / "requests.jsonl").write_text("".join(json.dumps(row, allow_nan=False, sort_keys=True)+"\n" for row in tape))
    report.update(fixture_sha256=sha256((args.out / "turnover-arrays.npz").read_bytes()).hexdigest(),
                  requests_sha256=sha256((args.out / "requests.jsonl").read_bytes()).hexdigest(),
                  source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    (args.out / "receipt.json").write_text(json.dumps(report, allow_nan=False, indent=2)+"\n")
    print("TURNOVER_DATA_READY", report["queries"], report["unforced_guard_refusals"],
          report["table_native_disagreements_on_accept"], report["fixture_sha256"], flush=True)


if __name__ == "__main__":
    main()
