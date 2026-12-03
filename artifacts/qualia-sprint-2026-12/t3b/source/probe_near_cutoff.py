"""Replay a distinct-row cutoff refusal on the pinned public Digits fixture.

Use the fixed-universe device-fixture.npz and the three module directories from
the worktree root. The imports intentionally reuse the exact three matched arms.
The case digests and scores in the receipt were produced on one CPU thread.

    t3b_root=artifacts/qualia-gpu-sprint-2026-12-01/t3b-cross-device
    t3b_python=/private/tmp/sufficient-work-kv-round/capture/venv/bin/python
    witness=/private/tmp/sufficient-work-t3b-near-cutoff.vQx6yE
    rtk proxy env PYTHONPATH="scripts:$t3b_root/refresh:$t3b_root/fixed-universe" \
      OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
      "$t3b_python" -B "$witness/probe_near_cutoff.py" \
      --fixture "$t3b_root/fixed-universe/device-fixture.npz" \
      --output "$witness/recalculated.json"
"""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np
import torch

import probe_table_device as runner


FIXTURE_SHA256 = "40f9919d51cd51189b9a8c3aa01f40b6772e91889849e56dfbf3f54503cb5598"
RUNNER_SHA256 = "784107cccca9d5e72f5df605c2fb46142c39fe83b665fcb8ef31a44b6766447f"
ID_BLOCKS = (297, 145, 59)
SEED = 20261202
NUM_SHUFFLES = 16
CASES = (
    ((129, 63, 108), True, [355, 29, 542, 432, 190]),
    ((130, 62, 108), False, [355, 29, 542, 432, 190]),
    ((131, 61, 108), True, [355, 29, 542, 432, 143]),
)
FP32_MIDDLE = [355, 29, 542, 432, 143]
K = runner.refresh.K


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def index_digest(indices):
    return sha256(np.asarray(indices, dtype="<i8").tobytes()).hexdigest()


def panel_orders(counts):
    grouped = torch.tensor(np.repeat(ID_BLOCKS, counts), dtype=torch.int64)
    yield "grouped", grouped
    yield "reverse", grouped.flip((0,))
    rng = np.random.default_rng(SEED)
    for index in range(NUM_SHUFFLES):
        yield f"shuffle_{index:02d}", grouped[rng.permutation(len(grouped))]


def enclose(tables, pad, panel_ids, mapping, proposed):
    histogram = runner.count_rows(panel_ids, torch.ones_like(panel_ids), tables.shape[-1])
    raw_sums = tables @ histogram.double()
    lower = torch.nextafter(raw_sums[0] - pad, torch.full_like(pad, -torch.inf)).index_select(0, mapping)
    upper = torch.nextafter(raw_sums[1] + pad, torch.full_like(pad, torch.inf)).index_select(0, mapping)
    outsiders = torch.ones(len(mapping), dtype=torch.bool)
    outsiders[proposed] = False
    best_upper, upper_slot = upper.masked_fill(~outsiders, -torch.inf).max(dim=0)
    adjacent_gap = lower[proposed[:-1]] - upper[proposed[1:]]
    cutoff_gap = lower[proposed[-1]] - best_upper
    adjacent_gap = torch.nextafter(adjacent_gap, torch.full_like(adjacent_gap, -torch.inf))
    cutoff_gap = torch.nextafter(cutoff_gap, torch.full_like(cutoff_gap, -torch.inf))
    valid = (torch.isfinite(lower) & torch.isfinite(upper) & (lower <= upper)).all()
    strict = bool(valid and (adjacent_gap > 0).all() and cutoff_gap > 0)
    return strict, lower, upper, int(upper_slot), adjacent_gap, float(cutoff_gap)


def native_fresh(model64, source64, validation64, panel_ids, mapping):
    pool = tuple(t.index_select(0, mapping) for t in source64)
    panel = tuple(t.index_select(0, panel_ids) for t in validation64)
    stock = runner.stock
    direction, norm = stock.cosine.validation_direction(model64, panel)
    prepared = stock.fused.fused_prepare(model64, pool)
    scores, _, _ = stock.fused.fused_reverse_scores(model64[0], direction, prepared)
    order = stock.topk.top_index(scores, K + 1)
    return scores, order, float(norm)


def run(fixture_path):
    if digest(fixture_path) != FIXTURE_SHA256 or digest(runner.__file__) != RUNNER_SHA256:
        raise ValueError("unexpected fixture or device adapter")
    stock = runner.stock
    with np.load(fixture_path, allow_pickle=False) as fixture:
        weights = tuple(torch.from_numpy(fixture[f"weight_{i}"]) for i in range(4))
        biases = tuple(torch.from_numpy(fixture[f"bias_{i}"]) for i in range(4))
        source, validation = [tuple(torch.from_numpy(fixture[f"{group}_{kind}"]) for kind in ("features", "labels"))
                              for group in ("source", "validation")]
        mapping = torch.from_numpy(fixture["directed_state_maps"][0])
        checkpoint = fixture["checkpoint_sha256"].item()
        digits = fixture["digits_sha256"].item()
        splits = fixture["split_sha256"].tolist()
        table_arrays = runner.table_inputs(fixture["table_lo"], fixture["table_hi"], len(validation[0]))
    data = stock.t3.Fixture("digits_37_w1024", weights, biases, validation, source, {})
    if stock.cosine.checkpoint_hash(data) != checkpoint or checkpoint != runner.refresh.CHECKPOINT:
        raise ValueError("stored checkpoint words changed")
    if not torch.equal(mapping, torch.arange(len(mapping))):
        raise ValueError("expected the initial physical-slot mapping")
    tables, pad = (torch.from_numpy(array) for array in table_arrays)
    model32 = stock.cosine.moved_model(data, "cpu", torch.float32)
    model64 = stock.cosine.moved_model(data, "cpu", torch.float64)
    source64 = stock.cosine.moved(source, "cpu", torch.float64)
    validation64 = stock.cosine.moved(validation, "cpu", torch.float64)
    stock_cache = stock.cache_candidates(model32, source)
    val_cache = stock.cache_candidates(model32, validation)
    cases = []
    for counts, expected_acceptance, expected_native in CASES:
        variants = []
        for kind, panel_ids in panel_orders(counts):
            decision = runner.make_table_op(tables, pad, panel_ids, mapping)()
            accepted, proposed = bool(decision[0]), decision[1:]
            strict, low, high, outsider, adjacent, cutoff = enclose(tables, pad, panel_ids, mapping, proposed)
            scores, top_six, norm = native_fresh(model64, source64, validation64, panel_ids, mapping)
            native = top_six[:K].tolist()
            stock_rank = runner.make_stock_op(model32, validation, stock_cache, panel_ids, mapping)()[1:].tolist()
            factor_rank = runner.make_factor_op(val_cache, stock_cache, panel_ids, mapping)()[1:].tolist()
            table_then_fallback = proposed.tolist() if accepted else native
            if (accepted != strict or strict != expected_acceptance or native != expected_native
                    or table_then_fallback != expected_native):
                raise ArithmeticError(f"failed the table and native guard witness for {counts}, {kind}")
            expected_fp32 = expected_native if accepted else FP32_MIDDLE
            if stock_rank != expected_fp32 or factor_rank != expected_fp32:
                raise ArithmeticError(f"failed to reproduce the two observed CPU FP32 orders for {counts}, {kind}")

            variant = dict(kind=kind, ordered_panel_sha256=index_digest(panel_ids),
                           strict_acceptance=strict, table_proposal=proposed.tolist(),
                           fresh_native_fallback_used=not accepted, table_then_fallback=table_then_fallback,
                           stock_retained_fp32=stock_rank, factor_retained_fp32=factor_rank,
                           fresh_native_fp64_top_six=top_six.tolist(), native_validation_gradient_norm=norm,
                           native_fp64_fifth_minus_sixth=float(scores[top_six[4]] - scores[top_six[5]]),
                           exact_real_adjacent_lowers=adjacent.tolist(), exact_real_cutoff_lower=cutoff,
                           highest_outsider_upper_slot=outsider)
            if kind == "grouped":
                rows = []
                for slot in sorted(set(proposed.tolist() + top_six.tolist() + [outsider])):
                    source_id = int(mapping[slot])
                    rows.append(dict(slot=slot, source_id=source_id, source_label=int(source[1][source_id]),
                                     real_table_sum_interval=[float(low[slot]), float(high[slot])],
                                     table_sum_midpoint=float(low[slot] * .5 + high[slot] * .5),
                                     endpoint_sum_pad=float(pad[source_id]),
                                     native_fp64_score=float(scores[slot]),
                                     rescaled_native_fp64_score=float(scores[slot] * (len(panel_ids) * norm))))
                variant["grouped_candidate_rows"] = rows
            variants.append(variant)
        cases.append(dict(validation_id_multiplicities=dict(zip(ID_BLOCKS, counts, strict=True)), variants=variants))
    return dict(
        fixture_sha256=FIXTURE_SHA256, source_sha256=digest(__file__), device_runner_sha256=RUNNER_SHA256,
        stock_replay_sha256=digest(stock.__file__), refresh_sha256=digest(runner.refresh.__file__),
        digits_sha256=digits, checkpoint_sha256=checkpoint, split_sha256=splits,
        device="cpu", python=platform.python_version(), platform=platform.machine(), torch=torch.__version__,
        np_version=np.__version__, torch_threads=torch.get_num_threads(), torch_interop_threads=1,
        torch_float32_matmul_precision=torch.get_float32_matmul_precision(),
        validation_order_blocks=list(ID_BLOCKS), permutation_seed=SEED, random_permutations_per_case=NUM_SHUFFLES,
        state="initial 589-slot physical map", state_map_sha256=index_digest(mapping),
        cases_checked=sum(len(case["variants"]) for case in cases),
        calculation={
            "panel": "Concatenate the three validation IDs in listed block order at the given counts. "
                     "Also reverse the panel and shuffle the same grouped order 16 times with NumPy PCG64.",
            "endpoints": "Reuse the two pinned endpoint tables and FP64 gamma times absolute row pad from "
                         "the main runner. Count IDs with int64 index-add. Multiply each FP64 endpoint table "
                         "by the FP64 histogram. Apply the row pad and nextafter toward each infinity, then "
                         "gather by physical slot. Strictly positive adjacent and cutoff lower gaps suffice.",
            "gaps": "Each lower gap subtracts the compared upper endpoint from the selected lower endpoint "
                    "and rounds the difference down. Cutoff uses the maximum upper endpoint of all outsiders.",
            "fallback": "Fresh CPU FP64 ordered validation direction, active pool forward/reverse score, "
                        "and stable descending physical-slot rank, using the same stock fused rank arithmetic.",
            "scope": "Acceptance certifies exact-real order under the contraction assumptions from the "
                     "fixed-universe artifact. On refusal the returned order is the native CPU FP64 order. "
                     "Observed FP32 outcomes and equality across native FP64 permutations apply to these "
                     "checked rows and CPU software.",
        },
        cases=cases,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("refusing to replace a prior receipt")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with torch.no_grad():
        receipt = run(args.fixture)
    with args.output.open("x") as output:
        json.dump(receipt, output, indent=2, allow_nan=False)
        output.write("\n")


if __name__ == "__main__":
    main()
