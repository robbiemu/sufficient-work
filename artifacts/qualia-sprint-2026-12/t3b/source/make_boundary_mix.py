"""Derive a 59-panel T3b boundary stress fixture from the public stock fixture."""

import argparse
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path

import numpy as np
import torch

import probe_near_cutoff as witness


runner = witness.runner
refresh = runner.refresh
stock = runner.stock
SCHEMA_VERSION = 1
STOCK_SCHEMA_SHA256 = "8eea1c8fccf79fc27cec0435083384cf6139a5a43756bf453fa2110cf68c6661"
STOCK_SCHEDULE_SHA256 = "2faf56059c8a3cb8c05baf0ffe7164e3c1bcb987d3826abfc3e2680e25432d77"
WITNESS_SHA256 = "a66795712ba8f2cbc624583b38977423c8b41b73c209f8b981946017ad6aaba0"
SCHEDULE_ARRAYS = (
    "panel_rows", "panel_counts", "directed_state_maps", "blind_state_maps", "directed_native_orders",
    "blind_native_orders", "tie_state_map", "tie_panel_index", "tie_native_order",
)
MIDDLE_PANEL_SHA256 = (
    "9d6684322eca1ba80779f7131efe81c22fcc734f643e9c056342e185557993dd",
    "0f907bff1e85009cb3b0c98a1567a945856a0fdd09f58b635636d29a52b540ca",
    "7a4ff80827b25c20d71ef1781288f013ca07b656ff04d3d875f09591c085fa3b",
)


def json_digest(value):
    raw = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return sha256(raw).hexdigest()


def schema_digest(arrays):
    return json_digest({name: (array.dtype.name, array.shape) for name, array in arrays.items()})


def schedule_digest(arrays):
    return json_digest({"panel_names": arrays["panel_names"].tolist(),
                        **{name: witness.index_digest(arrays[name]) for name in SCHEDULE_ARRAYS}})


def build_mix(path, expected_sha):
    stock_sha = witness.digest(path)
    if stock_sha != expected_sha:
        raise ValueError("unexpected stock fixture archive hash")
    for source, pinned in ((witness, WITNESS_SHA256), (runner, witness.RUNNER_SHA256),
                           (stock, refresh.PANEL_REPLAY)):
        if witness.digest(source.__file__) != pinned:
            raise ValueError(f"unexpected source hash for {source.__name__}")
    with np.load(path, allow_pickle=False) as fixture:
        arrays = {name: fixture[name] for name in fixture.files}
    if arrays["schema_version"].item() != SCHEMA_VERSION or schema_digest(arrays) != STOCK_SCHEMA_SHA256:
        raise ValueError("unexpected stock fixture schema")
    if schedule_digest(arrays) != STOCK_SCHEDULE_SHA256:
        raise ValueError("unexpected stock fixture panels, maps, or native orders")
    if (arrays["checkpoint_sha256"].item() != refresh.CHECKPOINT
            or arrays["digits_sha256"].item() != stock.t3.DIGITS_SHA256
            or tuple(arrays["split_sha256"]) != refresh.SPLITS):
        raise ValueError("unexpected stock checkpoint or public Digits provenance")

    weights = tuple(torch.from_numpy(arrays[f"weight_{i}"]) for i in range(4))
    biases = tuple(torch.from_numpy(arrays[f"bias_{i}"]) for i in range(4))
    source, validation = [tuple(torch.from_numpy(arrays[f"{group}_{kind}"]) for kind in ("features", "labels"))
                          for group in ("source", "validation")]
    data = stock.t3.Fixture("digits_37_w1024", weights, biases, validation, source, {})
    if stock.cosine.checkpoint_hash(data) != refresh.CHECKPOINT:
        raise ValueError("stored checkpoint words changed")
    model64 = stock.cosine.moved_model(data, "cpu", torch.float64)
    source64, validation64 = (stock.cosine.moved(rows, "cpu", torch.float64) for rows in (source, validation))

    initial_map = arrays["directed_state_maps"][0]
    slots = torch.from_numpy(initial_map)
    if not torch.equal(slots, torch.arange(refresh.ACTIVE_ROWS)):
        raise ValueError("expected the initial physical-slot map")
    quiet_orders = arrays["directed_native_orders"][0]
    quiet_panels = arrays["panel_rows"]
    quiet_count = len(quiet_panels)
    counts, _, expected_order = witness.CASES[1]
    variants = list(islice(witness.panel_orders(counts), len(MIDDLE_PANEL_SHA256)))
    native, middle_panels, middle_names, middle_checks = [], [], [], []
    for (kind, ids), pinned_panel in zip(variants, MIDDLE_PANEL_SHA256, strict=True):
        if witness.index_digest(ids) != pinned_panel:
            raise ArithmeticError(f"unexpected {kind} boundary panel")
        scores, order, norm = witness.native_fresh(model64, source64, validation64, ids, slots)
        chosen = order[:refresh.K].tolist()
        gap = float(scores[order[refresh.K - 1]] - scores[order[refresh.K]])
        if chosen != expected_order or not (np.isfinite(norm) and norm > 0 and np.isfinite(gap) and gap > 0):
            raise ArithmeticError(f"fresh native FP64 boundary order diverged for {kind}")
        name = f"boundary_{kind}"
        middle_checks.append(dict(panel=quiet_count + len(middle_panels), name=name,
                                  ordered_panel_sha256=pinned_panel, native_order=chosen, native_cutoff_gap=gap))
        middle_names.append(name)
        middle_panels.append(ids.numpy())
        native.append(chosen)

    panels = np.concatenate((quiet_panels, np.stack(middle_panels)))
    orders = np.concatenate((quiet_orders, np.asarray(native, dtype=np.int64)))[None, :, :]
    tables, pad = (torch.from_numpy(array) for array in
                   runner.validate_inputs(arrays["table_lo"], arrays["table_hi"], panels, initial_map[None], orders))
    refused_panels = []
    for panel, panel_ids in enumerate(torch.from_numpy(panels)):
        accepted, *proposal = runner.make_table_op(tables, pad, panel_ids, slots)().tolist()
        if not accepted:
            refused_panels.append(panel)
        elif proposal != orders[0, panel].tolist():
            raise ArithmeticError(f"accepted table order diverged at panel {panel}")
    if refused_panels != [row["panel"] for row in middle_checks]:
        raise ArithmeticError(f"unexpected table refusal set: {refused_panels}")

    histograms = np.stack([np.bincount(ids, minlength=len(validation[0])) for ids in middle_panels])
    arrays.update(panel_rows=panels, panel_counts=np.concatenate((arrays["panel_counts"], histograms)),
                  panel_names=np.concatenate((arrays["panel_names"], np.asarray(middle_names))),
                  directed_state_maps=initial_map[None, :], directed_native_orders=orders,
                  blind_state_maps=arrays["blind_state_maps"][:0], blind_native_orders=orders[:0])
    receipt = dict(
        builder_sha256=witness.digest(__file__), stock_fixture_sha256=stock_sha,
        stock_schema_sha256=STOCK_SCHEMA_SHA256, stock_schedule_sha256=STOCK_SCHEDULE_SHA256,
        device_runner_sha256=witness.RUNNER_SHA256, witness_sha256=WITNESS_SHA256,
        schema_version=SCHEMA_VERSION, schema_sha256=schema_digest(arrays), schedule_sha256=schedule_digest(arrays),
        native_orders_sha256=witness.index_digest(orders), initial_state_sha256=witness.index_digest(initial_map),
        digits_sha256=stock.t3.DIGITS_SHA256, checkpoint_sha256=refresh.CHECKPOINT, split_sha256=refresh.SPLITS,
        quiet_panels=quiet_count, boundary_panels=middle_checks, refusal_panel_indices=refused_panels,
        middle_histogram=dict(zip(witness.ID_BLOCKS, counts, strict=True)),
    )
    return arrays, receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", type=Path, required=True, help="stock fixture from build_fixture.py")
    parser.add_argument("--fixture-sha256", default=witness.FIXTURE_SHA256, help="hash of the source archive")
    parser.add_argument("--npz", type=Path, required=True, help="new mixed fixture archive")
    parser.add_argument("--output", type=Path, required=True, help="new mixed fixture receipt")
    args = parser.parse_args()
    if args.npz == args.output or args.npz.exists() or args.output.exists():
        parser.error("use separate new paths for the mixed archive and receipt")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with torch.no_grad():
        arrays, receipt = build_mix(args.fixture, args.fixture_sha256)
    with args.npz.open("xb") as output:
        np.savez_compressed(output, **arrays)
    receipt["npz_sha256"] = witness.digest(args.npz)
    with args.output.open("x") as output:
        json.dump(receipt, output, indent=2, allow_nan=False)
        output.write("\n")
    print("T3B_BOUNDARY_MIX_PASS", receipt["npz_sha256"], receipt["refusal_panel_indices"], flush=True)


if __name__ == "__main__":
    main()
