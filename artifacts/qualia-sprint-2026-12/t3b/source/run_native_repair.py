"""Replay three native CPU fallback policies behind the same owned T3b table."""

import argparse
from fractions import Fraction
from inspect import getclosurevars
import json
import math
import os
from pathlib import Path
import platform
from time import perf_counter_ns

import numpy as np
import torch

import anchor
import probe as repair
import probe_t3b_fallback as fallback
import probe_table_host_ingress as ingress


ARMS = ("full_stable", "fp64_anchor", "fp32_anchor_pair")
ROUNDS = 3
SOURCE_PINS = (
    (anchor, "18a222eed94579400daa13b257790d48c29624558de2a79bb4566751477966b6"),
    (repair, "e33bc5f34694c2808b05d3bbe367060e98c2dbb646b5743caed9039d8b9064a8"),
    (fallback, "01d41e2245257639304ee7dee0c6025cf3e75a9ccdc78848579e49abd37a0030"),
    (ingress, "6cc55dfaba974f828ac8606fb39689aabbed9e2ba69a92f2484e74f9ce6a1f03"),
    (repair.mix, "19813126fa577fbe9a5cc9d61967928919c60a4d68ce1ec22c690f217a0d143e"),
    (repair.mix.witness, "a66795712ba8f2cbc624583b38977423c8b41b73c209f8b981946017ad6aaba0"),
)
stock = fallback.stock
digest = repair.mix.witness.digest
elapsed_ms = repair.elapsed_ms


def storage_bytes(tensors):
    stores = {t.untyped_storage().data_ptr(): t.untyped_storage().nbytes() for t in tensors}
    return sum(stores.values())


class Gate:
    """Keep the eager callable and all its tensor owners live through replay."""

    def __init__(self, device, tables, pad, panel, mapping):
        self.device = device
        start = perf_counter_ns()
        if device.type == "cuda":
            if (os.environ.get("NVIDIA_TF32_OVERRIDE") != "0" or torch.cuda.device_count() != 1
                    or torch.cuda.get_device_name(device) != "NVIDIA A100-SXM4-80GB"):
                raise ValueError("the CUDA pilot requires one A100 with TF32 disabled")
            torch.cuda.synchronize(device)
        runtime_ms = elapsed_ms(start)
        start = perf_counter_ns()
        self.panel = panel.to(device, copy=True)
        self.mapping = mapping.to(device, copy=True)
        self.eager = ingress.make_table_op(tables.to(device), pad.to(device), self.panel, self.mapping)
        upload_ms = elapsed_ms(start)
        self.call = self.eager
        self.graph = None
        if device.type == "cuda":
            import update_rank_refresh as capture

            if digest(capture.__file__) != fallback.CAPTURE_SHA:
                raise ValueError("unexpected CUDA capture helper")
            self.graph = capture.capture_rank(self.eager, device, "table_native_repair")
            self.call = self.graph.replay
        owned = [v for v in getclosurevars(self.eager).nonlocals.values() if isinstance(v, torch.Tensor)]
        if self.graph is not None:
            owned.append(self.graph.output)
        self.setup = dict(
            runtime_ms=runtime_ms, upload_and_bind_ms=upload_ms,
            graph_setup=self.graph.timing() if self.graph else None,
            resident_table_and_owned_query_tensor_bytes=storage_bytes(owned),
            host_panel_and_mapping_bytes=panel.nbytes + mapping.nbytes,
            decision_readback_bytes=6 * torch.int64.itemsize,
        )
        if self.graph is not None:
            self.setup["cuda_allocator_after_capture"] = dict(
                allocated_bytes=torch.cuda.memory_allocated(device), reserved_bytes=torch.cuda.memory_reserved(device))

    def load(self, panel, mapping):
        self.panel.copy_(panel)
        self.mapping.copy_(mapping)

    def query(self, panel, mapping):
        start = perf_counter_ns()
        self.load(panel, mapping)
        ingress_ms = elapsed_ms(start)
        start = perf_counter_ns()
        frame = self.call().cpu().tolist()
        return frame, ingress_ms, elapsed_ms(start)

    def event_diagnostic(self, cases):
        if self.graph is None:
            return None
        start = perf_counter_ns()
        first, last = (torch.cuda.Event(enable_timing=True) for _ in range(2))
        values = []
        for case, panel, mapping, truth, refuse in cases:
            self.load(panel, mapping)
            first.record()
            output = self.call()
            last.record()
            frame = output.cpu().tolist()
            check_frame(case, frame, truth, refuse)
            last.synchronize()
            values.append(dict(case=case, device_ms=first.elapsed_time(last)))
        return dict(samples=values, summary=fallback.summarize([v["device_ms"] for v in values]),
                    diagnostic_wall_ms=elapsed_ms(start))


def check_frame(case, frame, truth, refuse):
    if len(frame) != 6 or frame[0] != int(not refuse) or (not refuse and frame[1:] != truth):
        raise ArithmeticError(f"{case}: raw table decision {frame}, expected refuse={refuse} and order={truth}")


class NativePolicy:
    def __init__(self, arm, model, source, validation, tables, pad):
        self.arm = arm
        self.model = model
        self.source = source
        self.validation = validation
        self.tables = tables
        self.pad = pad
        self.cache = {}

    def complete(self, panel, mapping, phase):
        start = perf_counter_ns()
        map_key = repair.mix.witness.index_digest(mapping)
        full = self.arm == "full_stable"
        if full:
            key = map_key
        else:
            _, _, prefix, pair, outside, _ = repair.rank_certificate(self.tables, self.pad, panel, mapping)
            hist_key = repair.mix.witness.index_digest(torch.sort(panel).values)
            key = (map_key, hist_key, tuple(pair.tolist()))
        phase["candidate_search_and_key_ms"] = elapsed_ms(start)

        start = perf_counter_ns()
        if key not in self.cache:
            if full:
                active = fallback.ActiveMap(self.model, self.source)
                active.select_map(mapping)
                active.ensure()
                self.cache[key] = active
            else:
                packed_pair = pair if self.arm == "fp32_anchor_pair" else None
                self.cache[key] = anchor.make_anchor(
                    self.model, self.source, self.validation, panel, mapping, packed_pair)
            phase["cache_build_ms"] = elapsed_ms(start)
        state = self.cache[key]

        start = perf_counter_ns()
        direction, _ = repair.ordered_direction(self.model, self.validation, panel)
        phase["ordered_fp64_direction_ms"] = elapsed_ms(start)
        if full:
            start = perf_counter_ns()
            order = stock.cached_exact_rank(state.cache, direction, fallback.refresh.K)
            phase["stable_full_rank_ms"] = elapsed_ms(start)
            return order.tolist(), "full_stable"

        start = perf_counter_ns()
        lower, upper, _ = anchor.bound(state, direction)
        separated = anchor.protected(lower, upper, prefix, pair, outside)
        phase["anchor_bound_ms"] = elapsed_ms(start)
        if separated:
            if self.arm == "fp32_anchor_pair":
                _, pair_result = anchor.complete_pair(state, direction, pair)
                phase["pair_completion_ms"] = pair_result["completion_ms"]
                if pair_result["strict"]:
                    return [*prefix.tolist(), pair_result["ordered_slots"][0]], "pair"
            else:
                for first, second in (pair.tolist(), pair.flip((0,)).tolist()):
                    if lower[first] > upper[second]:
                        return [*prefix.tolist(), first], "anchor"
        start = perf_counter_ns()
        full_scores = repair.score_rows(self.model, direction, self.source, mapping)
        order = fallback.rank(full_scores)
        phase["stable_full_rank_ms"] = elapsed_ms(start)
        return order, "full_stable"

    def retained_bytes(self):
        if self.arm == "full_stable":
            return sum(storage_bytes((*c.cache.activations, *c.cache.cotangents, c.cache.norm_squares, c.slots))
                       for c in self.cache.values())
        return sum(c["retained_tensor_bytes"] for c in self.cache.values())


def audit_packed_pair(case, packed, direction, pair, pair_order, full, strict):
    actual, completion = anchor.complete_pair(packed, direction, pair)
    full_words = repair.native_words(full, pair)
    actual_words = repair.native_words(actual, range(len(pair)))
    full_denom = full[2].sqrt().index_select(0, pair)
    actual_denom = actual[2].sqrt()
    if (actual_words["squared_norm"] != full_words["squared_norm"]
            or not torch.equal(actual_denom.view(torch.int64), full_denom.view(torch.int64))):
        raise ArithmeticError(f"{case}: cached full-map squared-norm or denominator words changed")
    if not all(torch.isfinite(t).all().item() for t in actual):
        raise ArithmeticError(f"{case}: nonfinite packed completion scores or components")

    # The evaluations use identical full-map factors and denominator words.
    # Check both score rounding allowances independently in exact dyadics.
    factor = 2 * Fraction(anchor.ROUND_FACTOR) * Fraction(anchor.max_word(direction))
    additive = 2 * Fraction(anchor.ABSOLUTE)
    intervals, rows = {}, []
    for index, slot in enumerate(pair.tolist()):
        center, native = (Fraction(float(t)) for t in (actual[0][index], full[0][slot]))
        radius = factor * Fraction(float(packed["coeff"][slot])) + additive
        lower, upper = center - radius, center + radius
        difference = abs(center - native)
        if not lower <= native <= upper:
            raise ArithmeticError(f"{case} slot {slot}: actual packed score misses native enclosure "
                                  f"(difference {float(difference):.17g}, allowance {float(radius):.17g})")
        intervals[slot] = (lower, upper)
        rows.append(dict(slot=slot, absolute_difference=float(difference),
                         outward_allowance=math.nextafter(float(radius), math.inf)))
    first, second = pair_order.tolist()
    gap = intervals[first][0] - intervals[second][1]
    if (completion["strict"] != strict or (gap > 0) != strict
            or completion["ordered_slots"] != [first, second]):
        raise ArithmeticError(f"{case}: packed completion order or refusal changed "
                              f"({completion=}, independent lower gap {float(gap):.17g})")
    return dict(completion=completion, exact_radius_checks=rows, all_native_scores_enclosed=True,
                independent_lower_gap=float(gap), denominator_words_equal=True,
                completion_words=actual_words, full_words=full_words,
                completion_words_equal_full={name: a == full_words[name] for name, a in actual_words.items()})


def native_audit(cases, model, source, validation, tables, pad):
    witnesses, anchors = [], {}
    for case, panel, mapping, truth, refuse in cases:
        fresh = fallback.fresh_scores(model, source, validation, panel, mapping)
        order = fallback.rank(fresh)
        if order != truth:
            raise ArithmeticError(f"{case}: target full CPU FP64 order {order} differs from {truth}")
        if refuse:
            lo, hi, prefix, pair, outside, allowed = repair.rank_certificate(tables, pad, panel, mapping)
            strict = case != "duplicate"
            required_pair = [143, 190] if strict else [0, 403]
            if pair.tolist() != required_pair or len(outside) != 583:
                raise ArithmeticError(f"{case}: candidate slots or exclusions changed")
            if not strict and (mapping[pair[0]] != mapping[pair[1]] or fresh[0][pair[0]] != fresh[0][pair[1]]):
                raise ArithmeticError(f"{case}: expected identical source IDs and tied full native scores")
            rank = stock.topk.top_index(fresh[0].index_select(0, pair), len(pair))
            pair_order = pair[rank]
            if [*prefix.tolist(), int(pair_order[0])] != truth:
                raise ArithmeticError(f"{case}: native prefix or pair would change the pinned order")

            direction, norm = repair.ordered_direction(model, validation, panel)
            full = repair.score_rows(model, direction, source, mapping)
            fallback.unchanged_words(fresh, full)
            baseline = fallback.ActiveMap(model, source)
            baseline.select_map(mapping)
            retained, _ = baseline.scores(validation, panel)
            fallback.unchanged_words(full, retained)

            key = (repair.mix.witness.index_digest(mapping),
                   repair.mix.witness.index_digest(torch.sort(panel).values), tuple(pair.tolist()))
            if key not in anchors:
                anchors[key] = (
                    anchor.make_anchor(model, source, validation, panel, mapping),
                    anchor.make_anchor(model, source, validation, panel, mapping, packed_pair=pair),
                )
            gates = {}
            for mode, state in zip(("fp64", "fp32"), anchors[key], strict=True):
                audit, lower, upper = anchor.certify(
                    state, direction, norm, len(panel), lo, hi, prefix, pair_order, outside)
                if (not np.all((lower <= full[0].numpy()) & (full[0].numpy() <= upper))
                        or not audit["certifies_prefix_and_exteriors"]
                        or audit["certifies_strict_two_row_order"] != (strict and mode == "fp64")
                        or audit["anchor_discrepancy_cap"] >= allowed):
                    raise ArithmeticError(f"{case}: target {mode} native anchor enclosure or branch changed {audit}")
                gates[mode] = audit

            completion = audit_packed_pair(case, anchors[key][1], direction, pair, pair_order, full, strict)
            direct = repair.score_rows(model, direction, source, mapping[pair])
            direct_words = repair.native_words(direct, range(len(pair)))
            direct_equal = {name: a == completion["full_words"][name] for name, a in direct_words.items()}
            witnesses.append(dict(
                case=case, native_order=order, pair=pair.tolist(), prefix=prefix.tolist(), exclusions=len(outside),
                direction_sha256=repair.direction_digest(direction), anchor_gates=gates, packed_audit=completion,
                direct_two_row_words=direct_words, direct_two_row_words_equal_full=direct_equal,
            ))
            print("T3B_NATIVE_WORD_AUDIT", case, "retained",
                  completion["completion_words_equal_full"], "direct", direct_equal, flush=True)
    return witnesses


def cycle(gate, policies, cases):
    rng = np.random.default_rng(7038)
    for round_id in range(ROUNDS):
        for pos, case_index in enumerate(rng.permutation(len(cases))):
            case, panel, mapping, truth, refuse = cases[int(case_index)]
            first = (round_id + pos) % len(ARMS)
            results = {}
            for arm in (*ARMS[first:], *ARMS[:first]):
                start = perf_counter_ns()
                frame, ingress_ms, table_ms = gate.query(panel, mapping)
                check_frame(case, frame, truth, refuse)
                phase = dict(ingress_ms=ingress_ms, table_and_readback_ms=table_ms)
                order, branch = policies[arm].complete(panel, mapping, phase) if refuse else (frame[1:], "table")
                wall_ms = elapsed_ms(start)
                expected_branch = "table"
                if refuse:
                    expected_branch = "full_stable" if case == "duplicate" else dict(
                        full_stable="full_stable", fp64_anchor="anchor", fp32_anchor_pair="pair")[arm]
                if branch != expected_branch or order != truth:
                    raise ArithmeticError(
                        f"{case} round {round_id} {arm}: {frame=} {branch=} {order=}, "
                        f"expected {expected_branch=} and {truth=}")
                results[arm] = dict(wall_ms=wall_ms, raw_table_frame=frame, branch=branch,
                                    ordered_slots=order, phases=phase)
            yield dict(round=round_id, case=case, arms=results)


def summary(mixed, duplicates, common_setup_ms):
    summarize = fallback.summarize
    output = {}
    for arm in ARMS:
        regular = [row["arms"][arm] for row in mixed]
        warm = [row["arms"][arm] for row in mixed if row["round"] > 0]
        first_round = [row["arms"][arm] for row in mixed if row["round"] == 0]
        dup = [row["arms"][arm] for row in duplicates]
        view = lambda rows: summarize([row["wall_ms"] for row in rows])
        output[arm] = dict(
            mixed=view(regular), mixed_warm_rounds=view(warm),
            table_accepted=view([row for row in regular if row["branch"] == "table"]),
            boundary_cold=view([row for row in regular if "cache_build_ms" in row["phases"]]),
            boundary_warm=view([row for row in regular if row["branch"] != "table"
                                and "cache_build_ms" not in row["phases"]]),
            duplicate_cold=view(dup[:1]), duplicate_warm=view(dup[1:]),
            cold_first_59_with_common_setup_ms=common_setup_ms + sum(row["wall_ms"] for row in first_round),
            session_with_duplicate_and_common_setup_ms=common_setup_ms
            + sum(row["wall_ms"] for row in regular + dup),
        )
    return output


def run(args):
    source_pins = {module.__name__: digest(module.__file__) for module, _ in SOURCE_PINS}
    if any(source_pins[module.__name__] != expected for module, expected in SOURCE_PINS):
        raise ValueError(f"a staged source hash differs: {source_pins}")
    start = perf_counter_ns()
    arrays, data = fallback.load_fixture(args)
    panel_ids, mappings, truth = (arrays[name] for name in
                                 ("panel_rows", "directed_state_maps", "directed_native_orders"))
    tables, pad = (torch.from_numpy(a) for a in ingress.validate_inputs(
        arrays["table_lo"], arrays["table_hi"], panel_ids, mappings, truth))
    panels, mapping = torch.from_numpy(panel_ids), torch.from_numpy(mappings[0])
    tie_map = torch.from_numpy(arrays["tie_state_map"])
    duplicate = ("duplicate", panels[int(arrays["tie_panel_index"])], tie_map,
                 arrays["tie_native_order"].tolist(), True)
    cases = [(str(i), panel, mapping, expected, i in fallback.BOUNDARY)
             for i, (panel, expected) in enumerate(zip(panels, truth[0].tolist(), strict=True))]
    model = stock.cosine.moved_model(data, "cpu", torch.float64)
    source, validation = (stock.cosine.moved(rows, "cpu", torch.float64) for rows in (data.pool, data.validation))
    if any(t.is_pinned() for t in (panels, mapping, tie_map)):
        raise ValueError("expected pageable host inputs")
    host_load_ms = elapsed_ms(start)

    start = perf_counter_ns()
    native_receipt = native_audit([*cases, duplicate], model, source, validation, tables, pad)
    audit_ms = elapsed_ms(start)
    print("T3B_NATIVE_REFERENCE_PASS", len(cases) + 1, len(native_receipt), flush=True)

    start = perf_counter_ns()
    gate = Gate(torch.device("cuda:0" if args.device == "cuda" else "cpu"), tables, pad, panels[0], mapping)
    gate_setup_ms = elapsed_ms(start)
    common_setup_ms = host_load_ms + gate_setup_ms
    policies = {arm: NativePolicy(arm, model, source, validation, tables, pad) for arm in ARMS}
    mixed = list(cycle(gate, policies, cases))
    after_mixed_bytes = {name: policy.retained_bytes() for name, policy in policies.items()}
    print("T3B_NATIVE_MIX_PASS", len(mixed), flush=True)
    duplicates = list(cycle(gate, policies, [duplicate]))
    print("T3B_NATIVE_DUPLICATE_PASS", len(duplicates), flush=True)
    device_table = gate.event_diagnostic([*cases, duplicate])
    return dict(
        status="complete", device=str(gate.device), python=platform.python_version(), host=platform.machine(),
        torch=torch.__version__, numpy=np.__version__, cuda=torch.version.cuda,
        torch_cpu_parallel=torch.__config__.parallel_info(),
        gpu=torch.cuda.get_device_name(gate.device) if args.device == "cuda" else None,
        fixture_sha256=args.fixture_sha256, digits_sha256=stock.t3.DIGITS_SHA256,
        schedule_sha256=fallback.SCHEDULE_SHA, checkpoint_sha256=fallback.refresh.CHECKPOINT,
        source_pins={**source_pins, "runner": digest(__file__), "capture": fallback.CAPTURE_SHA},
        setup=dict(host_load_ms=host_load_ms, table_gate_ms=gate_setup_ms, common_setup_ms=common_setup_ms,
                   **gate.setup),
        common_host_tensor_bytes=storage_bytes((*model[0], *model[1], *source, *validation,
                                                 tables, pad, panels, mapping, tie_map)),
        policy_retained_tensor_bytes_after_mixed=after_mixed_bytes,
        policy_retained_tensor_bytes={name: policy.retained_bytes() for name, policy in policies.items()},
        mixed_samples=mixed, duplicate_samples=duplicates, summary=summary(mixed, duplicates, common_setup_ms),
        device_table_events=device_table,
        independent_reference=dict(cases=len(cases) + 1, timed_separately_ms=audit_ms,
                                   bitwise_full_retained_cases=len(native_receipt),
                                   enclosed_packed_pair_cases=len(native_receipt), boundary_cases=native_receipt),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu", "cuda"), required=True)
    parser.add_argument("--digits", type=Path, required=True)
    parser.add_argument("--fixture", type=Path, required=True)
    parser.add_argument("--fixture-sha256", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("choose a new output path")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with torch.no_grad():
        receipt = run(args)
    with args.output.open("x") as output:
        json.dump(receipt, output, indent=2, allow_nan=False)
        output.write("\n")
    print("T3B_NATIVE_REPAIR_COMPLETE", args.device, flush=True)


if __name__ == "__main__":
    main()
