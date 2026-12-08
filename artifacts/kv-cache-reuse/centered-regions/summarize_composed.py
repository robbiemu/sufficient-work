"""Account for the centered value reader on frozen staged and exact key routes."""
import argparse
import json
from pathlib import Path

from compare import compare
from summarize import load


def summarize(masses_path, keys_path):
    priced, priced_sha = load(masses_path)
    keys, key_sha = load(keys_path)
    assert priced["key_receipt_sha256"] == key_sha
    assert priced["manifest_sha256"] == keys["manifest_sha256"]
    result = dict(centered_receipt_sha256=priced_sha, key_receipt_sha256=key_sha,
                  manifest_sha256=priced["manifest_sha256"], panels={}, histories=[])
    panels = {"all": []}
    source = {h["id"]: h for h in keys["histories"]}
    assert set(source) == {h["id"] for h in priced["histories"]}
    for h in priced["histories"]:
        physical = source[h["id"]]
        assert h["store_sha256"] == physical["store_sha256"]
        older = {c["offset"]: c for c in physical["calls"]}
        assert set(older) == {c["offset"] for c in h["calls"]}
        calls = []
        for c in h["calls"]:
            key = older[c["offset"]]
            assert c["n"] == key["n"] and c["old_full"] == key["full"]["layer_bytes"]
            exact, stage = (c["methods"][mode] for mode in ("full", "staged"))
            for arm in (exact, stage):
                for group in arm["groups"]:
                    assert not group["fallback"] and len(group["bound"]) == len(group["observed"]) == 6
                    assert all(0 <= e <= upper + 1.e-13 and upper <= .05
                               for e, upper in zip(group["observed"], group["bound"]))
            calls.append(dict(offset=c["offset"], n=c["n"], dense=1024*c["n"],
                              exact_centered=exact["layer_bytes"], staged_centered=stage["layer_bytes"],
                              cheapest_exact=min(exact["layer_bytes"], c["old_full"]),
                              staged_legacy=key["staged"]["layer_bytes"],
                              maximum_bound=max(max(g["bound"]) for g in stage["groups"]),
                              maximum_observed=max(max(g["observed"]) for g in stage["groups"]),
                              unopened_classes=key["staged"]["groups"][1]["unopened_classes"]))
        source_read = sum(physical["source_read"].values())
        publication = {mode: sum(fields.values()) for mode, fields in physical["publication_writes"].items()}
        append = 1024 * (calls[-1]["n"] - calls[0]["n"])
        one_time = {"staged_centered": publication["staged"], "cheapest_exact": publication["full"]}
        cold = {mode: source_read + write + calls[0][mode] for mode, write in one_time.items()}
        lifetime = {mode: source_read + write + append + sum(c[mode] for c in calls)
                    for mode, write in one_time.items()}
        result["histories"].append(dict(id=h["id"], workload=h["workload"], source_read=source_read,
                                       publication=publication, exact_tail_append=append,
                                       cold_first=cold, lifetime=lifetime, calls=calls))
        panels["all"].extend(calls)
        panels.setdefault(h["workload"], []).extend(calls)
    for name, calls in panels.items():
        hist = [h for h in result["histories"] if name in (h["workload"], "all")]
        cold, lifetime = ([h[k]["staged_centered"] - h[k]["cheapest_exact"] for h in hist]
                          for k in ("cold_first", "lifetime"))
        result["panels"][name] = dict(
            matched_centered=compare(calls, "staged_centered", "exact_centered"),
            best_exact=compare(calls, "staged_centered", "cheapest_exact"),
            previous_values=compare(calls, "staged_centered", "staged_legacy"),
            maximum_bound=max(c["maximum_bound"] for c in calls),
            maximum_observed=max(c["maximum_observed"] for c in calls),
            cold_first_delta_bytes=sum(cold), cold_first_wins=sum(x < 0 for x in cold),
            lifetime_delta_bytes=sum(lifetime), lifetime_wins=sum(x < 0 for x in lifetime),
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("centered", "keys", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    report = summarize(args.centered, args.keys)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
