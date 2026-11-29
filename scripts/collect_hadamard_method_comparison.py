#!/usr/bin/env python3
"""Collect the layer comparisons and freeze the arms for the Qwen forward replay."""

import argparse
import json
from pathlib import Path

import numpy as np

from replay_hadamard_matched_clip import ALPHA, digest
from replay_hadamard_practical import DOMAINS, WIDTH


def compare_domains(candidate, reference):
    paired = {}
    for domain in DOMAINS:
        row = candidate[domain]
        baseline = reference[domain]
        docs = row["doc_sse"]
        if docs.keys() != baseline["doc_sse"].keys():
            raise ValueError("layer scores do not have the same documents")
        paired[domain] = {
            **{key: value for key, value in row.items() if key not in ("doc_sse", "output_error_components")},
            "n_documents": len(docs),
            "relative_layer_sse_vs_dyadic": row["layer_sse"] / baseline["layer_sse"],
            "relative_token_p99_vs_dyadic": row["token_p99"] / baseline["token_p99"],
            "documents_over_10_percent_worse_than_dyadic": sum(
                value > 1.10 * baseline["doc_sse"][doc] for doc, value in docs.items()
            ),
        }
        if "output_error_components" in row:
            paired[domain]["output_error_components"] = row["output_error_components"]
    return paired


def assemble(args, reports):
    selector = reports["selector"]
    names = selector["projections"].keys()
    cohorts = {key: selector[key] for key in ("checkpoint_revision", "original_sha256", "fresh_sha256")}
    for report in reports.values():
        if any(report[field] != value for field, value in cohorts.items()) or report["projections"].keys() != names:
            raise ValueError("method reports use different checkpoint, data or projection list")
    methods = {}
    projections = {}

    for name in names:
        selector_layer = selector["projections"][name]
        anchor = selector_layer["metrics"]["dyadic"]["fresh"]
        local = {}
        projections[name] = local

        def save(method, metrics, settings, model_policy=None):
            local[method] = {"fresh": compare_domains(metrics, anchor), **settings}
            if model_policy is not None:
                methods.setdefault(method, {})[name] = model_policy

        for key, row in selector_layer["metrics"].items():
            label = "reference" if key == "seed_search" else key
            policy = {"kind": "walsh", "signs": row["policy"]["signs"], "alpha": row["policy"]["alpha"]}
            replay = key in ("seed_search", "dyadic", "coordinate_conditional_expectation", "projection_tuned_clip")
            settings = {"timing": selector_layer["timing"].get(key), "calibration_crest": row["calibration_crest"],
                        "calibration_sse": row["policy"]["calibration_sse"], "alpha": policy["alpha"]}
            save(label, row["fresh"], settings, policy if replay else None)

        for key, row in reports["related"]["projections"][name]["metrics"].items():
            if key in ("plain", "dyadic"):
                for domain in DOMAINS:
                    np.testing.assert_allclose(row["fresh"][domain]["layer_sse"],
                                               selector_layer["metrics"][key]["fresh"][domain]["layer_sse"], rtol=1e-11)
                continue
            replay = key in ("gha_median", "gha_selected", "l2_smoothrot_joint", "narita_sampled_joint")
            settings = {k: v for k, v in row.items() if k not in ("fresh", "paired", "parameters")}
            save(key, row["fresh"], settings, {"kind": "walsh", "alpha": ALPHA, **row["parameters"]} if replay else None)

        atom_quarot = reports["atom_quarot"]["projections"][name]
        for key, row in atom_quarot["fresh"].items():
            if key.startswith("walsh"):
                continue
            settings = {"activation_layout": atom_quarot["activation_storage"][key]}
            model_policy = None
            if key in ("atom_mixed", "atom_reordered_a4"):
                model_policy = {"kind": "atom", "order": atom_quarot["atom_order"], "matched_backend": False,
                                "keepers": settings["activation_layout"]["int8_channels"]}
            if key in ("quarot_token", "quarot_group128_backend"):
                model_policy = {"kind": "quarot", "matched_backend": key.endswith("_backend"),
                                "quant_width": WIDTH if "group128" in key else atom_quarot["weight_shape"][1]}
            save(key, row, settings, model_policy)

        for variant, filename in (("flatquant", args.flatquant_parameters), ("flatquant_block", args.block_parameters)):
            if variant not in reports:
                continue
            layer = reports[variant]["projections"][name]
            with np.load(filename, allow_pickle=False) as arrays:
                index = list(arrays["projection_names"]).index(name)
                for track, row in layer.items():
                    if "fresh" not in row:
                        continue
                    model_policy = {"kind": "flatquant", **{
                        field: arrays[f"p{index}_{track}_{field}"].tolist() for field in ("left", "right", "scale", "clip")
                    }}
                    save(f"{variant}_{track}", row["fresh"], {field: value for field, value in row.items()
                                                             if field != "fresh"}, model_policy)
    details = {key: {field: value for field, value in report.items() if field != "projections"}
               for key, report in reports.items()}
    details["atom_quarot"]["projection_setups"] = {
        name: {key: row[key] for key in ("timings", "quarot_factor_orders", "quarot_paley_prime")}
        for name, row in reports["atom_quarot"]["projections"].items()
    }
    return {**cohorts, "projections": projections, "method_details": details}, {**cohorts, "methods": methods}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("selector", "related", "atom-quarot", "flatquant", "flatquant-parameters", "policies", "output"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    parser.add_argument("--flatquant-block", type=Path)
    parser.add_argument("--block-parameters", type=Path)
    parser.add_argument("--related-w4", type=Path, help="Separate W4A4 RTN sensitivity on the same rows")
    args = parser.parse_args()
    if (args.flatquant_block is None) != (args.block_parameters is None):
        parser.error("pass both the block report and its fitted parameters")
    sources = {key: getattr(args, key) for key in ("selector", "related", "atom_quarot", "flatquant", "flatquant_block")
               if getattr(args, key) is not None}
    reports = {key: json.loads(path.read_text()) for key, path in sources.items()}
    for variant, filename in (("flatquant", args.flatquant_parameters), ("flatquant_block", args.block_parameters)):
        if variant in reports and digest(filename) != reports[variant]["parameters_sha256"]:
            raise ValueError(f"fitted parameter checksum does not match {variant} report")
    local, policies = assemble(args, reports)
    args.policies.write_text(json.dumps(policies, separators=(",", ":"), allow_nan=False) + "\n")
    local["policies_sha256"] = digest(args.policies)
    local["report_hashes"] = {key: digest(path) for key, path in sources.items()}
    if args.related_w4 is not None:
        sensitivity = json.loads(args.related_w4.read_text())
        if sensitivity["projections"].keys() != local["projections"].keys():
            raise ValueError("W4A4 sensitivity uses different projections")
        for name, methods in sensitivity["projections"].items():
            baseline = reports["selector"]["projections"][name]["metrics"]["dyadic"]["fresh"]
            if any(methods["dyadic"][domain]["doc_sse"].keys() != baseline[domain]["doc_sse"].keys()
                   for domain in DOMAINS):
                raise ValueError("W4A4 sensitivity uses different documents")
        local["w4a4_rtn_sensitivity"] = {
            "configuration": sensitivity["configuration"],
            "projections": {name: {key: compare_domains(metrics, methods["dyadic"]) for key, metrics in methods.items()}
                            for name, methods in sensitivity["projections"].items()},
        }
        local["report_hashes"]["related_w4"] = digest(args.related_w4)
    args.output.write_text(json.dumps(local, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
