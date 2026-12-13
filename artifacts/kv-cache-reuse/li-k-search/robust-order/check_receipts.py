"""Cross-check the matched byte/word receipts; emit a compact summary from existing evidence."""
from decimal import Decimal
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent / "receipts"


def main():
    summary = []
    for family, sizes in (("cycle", [4096,16384,65536]), ("noise", [4096,16384,65536]), ("isotropic", [4096])):
        for n in sizes:
            stem = f"{family}-{n}.json"
            p = json.loads((BASE/stem).read_text())
            mean = json.loads((BASE/("mean-"+stem)).read_text())
            assert p["source_sha256"] == mean["source_sha256"] and mean["index_B"] == 896
            assert p["groups"].keys() == mean["groups"].keys()
            for tag, g in p["groups"].items():
                m = mean["groups"][tag]
                counts = dict(interval_heads=0, prior_monotone_heads=0, mean_pass_039=0, mean_pass_050=0,
                              intervals_with_true_mean_error_over_039=0, intervals_with_true_mean_error_over_050=0)
                ratio = Decimal(0)
                for j, h in enumerate(g["individual_heads"]):
                    observer = h["dense_observer"]
                    ratio = max(ratio, Decimal(observer["RMS_error_ratio_upper"]))
                    passed = h["reader"]["branch"] == "intervals"
                    counts["interval_heads"] += passed
                    counts["prior_monotone_heads"] += h["previous"]["branch"] != "dense"
                    if not passed:
                        assert observer["output_FP32_sha256"] == h["dense_output_FP32_sha256"]
                    for scale, threshold in (("039", Decimal(".039")), ("050", Decimal(".05"))):
                        result = m["targets"][scale]["individual_heads"][j]
                        mean_passed = result["branch"] != "dense_after_width"
                        expected = mean["rounded_uniform_sha256"] if mean_passed else h["dense_output_FP32_sha256"]
                        assert result["output_sha256"] == expected
                        truth = m["queries"][j]
                        if mean_passed:
                            assert Decimal(truth["actual_uniform_RMS_upper"]) <= threshold
                            assert truth["oracle_width_"+scale] == "pass"
                        counts["mean_pass_"+scale] += mean_passed
                        if passed and Decimal(truth["actual_uniform_RMS_lower"]) > threshold:
                            counts["intervals_with_true_mean_error_over_"+scale] += 1
                assert ratio <= Decimal(".039")
                summary.append(dict(family=family, rows=n, group=tag, **counts,
                                    intervals_four_head_B=g["new_four_head_shared"]["total_read_B"],
                                    prior_four_head_B=g["previous_four_head_shared"]["total_read_B"],
                                    mean_039_four_head_B=m["targets"]["039"]["four_head_shared"]["total_read_B"],
                                    mean_050_four_head_B=m["targets"]["050"]["four_head_shared"]["total_read_B"],
                                    dense_B=g["dense_four_head_shared_KV_B"], max_actual_RMS_upper=str(ratio)))
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
