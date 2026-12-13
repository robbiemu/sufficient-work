"""Replay the sealed independent readers on the explicitly pinned second text."""
import argparse
from contextlib import ExitStack
from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
DEV = HERE.parent / "local-envelope"
BRANCH = HERE.parents[1]
NATIVE = BRANCH / "heldout-native"
RESULTS = NATIVE / "results"
POLICY = BRANCH / "local-envelope"
ROOT = HERE.parents[4]
INPUT_SHA = "82cf6b3e8a3e096b359278b262de7b0a86f21125ce68cad17925d41a9dabf536"
CODE_SHA = "a79271a295b9403acc59cd997cd276d9bc1685dbccdea1d606b7d910ebc396d5"
REVIEW_SHA = "9e7018760e40e26c70697a5a709041872b52c016b143dff23b7ba527eb97753b"
DESIGN_SHA = "14bea2e3dfee9de023c835a612deb68351a1302dac3c682139367c7f1e4eec60"
FAMILIES = ("screen", "closure", "progressive", "packing", "adaptive", "allkeys")
KINDS = ("mass_1_over_40", "RMS_mass", "RMS_value")
LAYERS = (0, 13, 27)

sys.path.insert(0, str(DEV))
import adaptive
import allkey_control
import common
import nested
import packet
import probability
import static


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def validate_manifest(path, base, pinned):
    assert file_hash(path) == pinned
    files = {}
    for line in path.read_text().splitlines():
        required, name = line.split("  ", 1)
        source = (base / name).resolve()
        assert source.is_relative_to(base) and file_hash(source) == required
        files[name] = required
    return files


def checked_inputs(layer):
    validate_manifest(DEV / "SHA256SUMS", DEV, REVIEW_SHA)
    policy = validate_manifest(POLICY / "frozen-panel.sha256", ROOT, CODE_SHA)
    assert file_hash(NATIVE / "design.md") == DESIGN_SHA
    manifest_file = NATIVE / "capture" / "manifest.json"
    assert file_hash(manifest_file) == INPUT_SHA
    data = json.loads(manifest_file.read_text())
    assert data["layers"] == list(LAYERS) and data["query_heads"] == [0, 1]
    assert data["head_dimension"] == 128 and data["native_group_size"] == 2 and data["kv_group"] == 0
    assert data["model"] == "Qwen/Qwen3-0.6B" and data["dtype"] == "bfloat16"
    assert data["revision"] == "c1899de289a04d12100db370d81485cdf75e47ca"
    pinned = {}
    for name in FAMILIES:
        path = RESULTS / f"{name}-{layer:02}.json"
        wrap = json.loads(path.read_text())
        assert wrap["capture_manifest_sha256"] == INPUT_SHA
        assert wrap["protocol_sha256"] == file_hash(POLICY / "panel-protocol.md")
        for script, value in wrap["source_sha256"].items():
            assert policy[(POLICY / script).relative_to(ROOT).as_posix()] == value
        assert wrap["result"]["layer"] == layer
        pinned[name] = wrap
    return pinned


def view_receipts(directory, layer, given):
    # The first review's numeric assertions use the standalone wrapper names.
    # Translate their outer shape. The inner numerical payloads stay byte-equivalent as JSON values.
    for name in ("screen", "closure", "progressive", "adaptive", "packing"):
        value = given[name]["result"]
        if name == "packing":
            filename = "packing.json"
            outer = {"layers": [value]}
        else:
            filename = f"{name}-{layer:02}.json"
            outer = {"layer_result" if name == "screen" else "result": value}
        (directory / filename).write_text(json.dumps(outer, separators=(",", ":")))


class FullObserver:
    """Post-decision reference for both the published 53-bit and tighter real-weight bounds."""
    def __init__(self, keys, values, query, layer, rows):
        kg, qg = common.grid(keys), common.grid(query)
        dot = common.integer_dot(common.decode(keys, kg), common.decode(query, qg))
        maxima = dot.max(axis=0)
        arithmetic = common.Tickets(kg + qg)
        low = arithmetic.floors(dot, maxima)
        high = np.minimum(common.T, low + 1)
        value_grid = common.grid(values)
        vi = common.decode(values, value_grid)
        scaled = 1 << (149 + value_grid)
        energy = common.sqnorms(vi)
        self.extreme = [int(z) * scaled for z in abs(vi).max(axis=0)]
        self.heads = []
        for h in range(2):
            weight = low[:, h].astype(object)
            mass = int(weight.sum())
            spread = sum(map(int, high[:, h] - low[:, h]))
            numer = (weight @ vi) * scaled
            denominator = mass * int(weight @ energy) * scaled**2
            assert denominator > 0
            self.heads.append((mass, spread, numer, denominator))
        p = (rows - 64) // 128 * 128
        marks, _, _ = common.tape(layer, rows, p)
        keep = np.ones(rows, dtype=bool)
        keep[:p] = (marks[:, None] <= low[:p]).any(axis=1)
        wlo, whi = probability.weight_bounds(arithmetic, dot, maxima)
        self.first_level = []
        for h in range(2):
            omitted_l, omitted_h = wlo[~keep, h].sum(), whi[~keep, h].sum()
            kept_l, kept_h = wlo[keep, h].sum(), whi[keep, h].sum()
            lo = Fraction(omitted_l, omitted_l + kept_h)
            hi = Fraction(omitted_h, omitted_h + kept_l)
            assert hi <= Fraction(1, 40) or lo > Fraction(1, 40)
            self.first_level.append({"true_fraction_interval": [str(lo), str(hi)], "at_most_1_over_40": hi <= Fraction(1,40)})
        self.pool_hit_count = int(keep[:p].sum())

    def reproduce_published(self, head, words):
        mass, spread, numer, denominator = self.heads[head]
        squared = 0
        for a, v, raw in zip(numer, self.extreme, words):
            x = probability.fp_units(raw)
            residual = abs(int(a) - mass * x) + spread * (v + abs(x))
            squared += residual * residual
        return isqrt((squared * 10**16 - 1) // denominator) + 1 if squared else 0


def run(layer):
    given = checked_inputs(layer)
    selected = NATIVE / "capture"
    with TemporaryDirectory(prefix="heldout-reader-wrappers-") as td, ExitStack() as ctx:
        directory = Path(td)
        view_receipts(directory, layer, given)
        ctx.enter_context(patch.object(common, "CAPTURE", selected))
        ctx.enter_context(patch.object(common, "MANIFEST", INPUT_SHA))
        for mod in (nested, packet, adaptive, static):
            ctx.enter_context(patch.object(mod, "SUBJECT", directory))
        data = common.read_layer(layer)
        assert data["query_positions"].tolist() == [4096, 4097, 16384, 16385]
        assert data["query_words"].shape == (4, 2, 128)
        assert data["key_words"].shape == data["value_words"].shape == (16386, 128)
        witnesses = {}
        trace = []
        original_walk = adaptive.head_walk

        def record(reader, numeric, head, maximum, seed, kind, norm, exact_fine):
            ids, words, info = original_walk(reader, numeric, head, maximum, seed, kind, norm, exact_fine)
            n = reader.s.n
            if n not in witnesses:
                j = data["query_positions"].tolist().index(n - 1)
                witnesses[n] = FullObserver(data["key_words"][:n], data["value_words"][:n],
                                            data["query_words"][j], layer, n)
            original_mass = witnesses[n].reproduce_published(head, words)
            upper = info["sound_unopened_mass_upper_ticks"]
            lower = info["retained_weight_floor_ticks"]
            trace.append({"rows": n, "kind": kind, "head": head,
                          "ordinary_gate": 39 * upper <= lower,
                          "unopened_upper_ticks": upper, "retained_lower_ticks": lower,
                          "dense_observer_ceil_1e8": original_mass,
                          "retained_ID_sha256": common.ids_hash(ids), "FP32_sha256": common.digest(words.tobytes())})
            return ids, words, info

        # The observer receives only completed walks. It cannot choose the query's next line or retained ID.
        ctx.enter_context(patch.object(adaptive, "head_walk", record))
        nested_results = nested.run(layer)
        packet_results = packet.run(layer, nested_results)
        static_results = static.scan_catalog(layer, data)
        adaptive_results = adaptive.run(layer)
        allkeys_results = allkey_control.run(layer, given["allkeys"]["result"])
        assert len(trace) == 4 * len(KINDS) * 2 * 2
        index = 0
        for j, n in enumerate((4097,4098,16385,16386)):
            for kind in KINDS:
                for variant in ("eager", "lazy"):
                    reported = given["adaptive"]["result"]["calls"][j]["criteria"][kind][variant]
                    for h in range(2):
                        event = trace[index]
                        index += 1
                        assert (event["rows"], event["kind"], event["head"]) == (n,kind,h)
                        details = reported["heads"][h]
                        assert event["dense_observer_ceil_1e8"] == details["dense_original_RMS_error_upper_times_1e8"]
                        assert event["retained_ID_sha256"] == details["retained_order_sha256"]
                        event["variant"] = variant
        return {"layer": layer, "review_program_manifest_sha256": REVIEW_SHA, "frozen_subject_sha256": CODE_SHA,
                "capture_manifest_sha256": INPUT_SHA, "selection_plan_sha256": DESIGN_SHA,
                "input_receipt_sha256": {name:file_hash(RESULTS / f"{name}-{layer:02}.json") for name in FAMILIES},
                "nested": nested_results, "packet": packet_results, "static": static_results,
                "closures": adaptive_results, "allkeys": allkeys_results, "observed_stops": trace,
                "fixed_default_true_omission": [{"rows": n, "pool_hits": w.pool_hit_count, "heads": w.first_level}
                                                for n,w in witnesses.items()]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layer", type=int, choices=LAYERS, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    common.dumps(args.output, run(args.layer))
