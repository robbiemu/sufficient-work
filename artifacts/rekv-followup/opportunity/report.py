"""Summarize matched prompt and profile effects and verify archived fifth rows."""

from argparse import ArgumentParser
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

import replay
from report_access import best_portfolio, charge as archived_charge

RAW_PAGE = 16384
COEFFICIENT_LINES = 256
PAGE_COST = RAW_PAGE + COEFFICIENT_LINES
SPILL = 16384
MATCHED = ("same_prefix_fixed", "switch", "live")
COMPARISONS = (("portfolio", "same_prefix_fixed"), ("portfolio", "switch"),
               ("portfolio", "live"), ("same_prefix_fixed", "switch"),
               ("same_prefix_fixed", "live"), ("switch", "live"))


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return [json.loads(line) for line in handle]


def effect(values):
    return dict(total=sum(values), wins=sum(v > 0 for v in values),
                ties=sum(v == 0 for v in values), regressions=sum(v < 0 for v in values),
                worst=min(values, default=0), best=max(values, default=0))


def record(row, name):
    arms = row["policy"]
    if name in MATCHED and "shared_fixed" in arms:
        return arms["shared_fixed"]
    return arms[name]


def priced(rec, mode, name):
    bill = rec["charged"]
    if mode == "resident":
        return bill - rec["command"]
    if mode == "spill":
        added = len(rec["switch_heads"]) if name == "switch" else int(rec["short_read"] > 0)
        checkpoints = max(0, (len(rec["pages"]) - 1) // 32)
        return bill + SPILL * (checkpoints + added)
    if mode == "switch_dispatch":
        return bill + 128 * len(rec["switch_heads"])
    if mode == "switch_gain_transfer":
        traffic = 96 * 8 if rec["short_write"] and name == "switch" else 0
        return bill + traffic
    return bill


def contrast(rows, baseline, candidate):
    def deltas(mode):
        return [priced(record(row, baseline), mode, baseline) -
                priced(record(row, candidate), mode, candidate) for row in rows]

    pages = [len(record(row, baseline)["pages"]) -
             len(record(row, candidate)["pages"]) for row in rows]
    output = {"pages_saved": effect(pages), "bytes_saved": effect(deltas("equal"))}
    for mode in ("resident", "spill", "switch_dispatch", "switch_gain_transfer"):
        output[f"{mode}_bytes_saved"] = sum(deltas(mode))
    if baseline == "portfolio":
        output["comparator_commands_free_bytes_saved"] = sum(
            priced(record(row, baseline), "resident", baseline) - record(row, candidate)["charged"]
            for row in rows)
    return output


def gain_effect(pair):
    return dict(groups=len(pair), decisions=sum(live["short_read"] > 0 for live, _ in pair),
                changed_orders=sum(live["pages"] != frozen["pages"] for live, frozen in pair),
                pages_saved=effect([len(frozen["pages"]) - len(live["pages"]) for live, frozen in pair]),
                bytes_saved=effect([frozen["charged"] - live["charged"] for live, frozen in pair]),
                extra_snapshot_traffic=sum(frozen["retained_forecast_bytes"] for _, frozen in pair))


def aggregate(rows, breakdown=True):
    comparisons = {f"{b}_to_{c}": contrast(rows, b, c) for b, c in COMPARISONS}
    policies = {}
    for name in ("portfolio", *MATCHED):
        selected = [record(row, name) for row in rows]
        totals = dict(groups=len(rows), exact_pages=sum(len(r["pages"]) for r in selected),
                      raw_bytes=sum(len(r["pages"]) * RAW_PAGE for r in selected),
                      coefficient_bytes=sum(len(r["pages"]) * COEFFICIENT_LINES for r in selected),
                      charged_bytes=sum(r["charged"] for r in selected),
                      command_bytes=sum(r["command"] for r in selected),
                      shortlist_write_bytes=sum(r["short_write"] for r in selected),
                      shortlist_read_bytes=sum(r["short_read"] for r in selected),
                      broad_continuation_bytes=sum(r["broad"] for r in selected),
                      dense_fallbacks=sum(r["fallback_bytes"] > 0 for r in selected),
                      decisions=(sum(len(r["switch_heads"]) for r in selected) if name == "switch" else
                                 sum(r["short_read"] > 0 for r in selected)),
                      list_constructions=sum(r["short_write"] > 0 for r in selected),
                      max_guard=max(r["pressure"] for r in selected))
        tighter = [r["young_same_order"] for r in selected if "young_same_order" in r]
        if tighter:
            saved = [item["saved_pages"] for item in tighter]
            named = sum(saved) * PAGE_COST
            handoff = sum(item["extra_two_way_compact_bytes"] for item in tighter)
            rescan = sum(item["extra_coefficient_rescan_bytes"] for item in tighter)
            wider = sum(8192 for item in tighter if item["pages"])
            totals["young"] = dict(groups=len(tighter), pages_saved=effect(saved),
                                   named_bytes_saved=named, added_compact_bytes=handoff,
                                   bytes_net_compact=named - handoff,
                                   added_rescan_bytes=rescan,
                                   bytes_net_compact_and_rescan=named - handoff - rescan,
                                   bytes_net_fixed_wide_record=named - wider,
                                   square_root_endpoints=12 * sum(y["pages"] + 1 for y in tighter),
                                   optimistic_young_rejections=sum(
                                       item.get("optimistic_young_passed") is False for item in tighter),
                                   checked_against_dense=sum("reference_error" in y for y in tighter),
                                   earlier_issuances_checked_against_dense=sum(
                                       "reference_error" in y and y["saved_pages"] > 0 for y in tighter))
        feedback = [r["young_feedback"] for r in selected if "young_feedback" in r]
        if feedback:
            matched = [r for r in selected if "young_feedback" in r]
            totals["young_feedback"] = dict(
                groups=len(feedback), exact_pages=sum(len(r["pages"]) for r in feedback),
                savings_vs_original_pages=effect([len(old["pages"]) - len(new["pages"])
                                                  for old, new in zip(matched, feedback)]),
                savings_vs_original_bytes=effect([old["charged"] - new["charged"]
                                                  for old, new in zip(matched, feedback)]),
                changed_orders=sum(old["pages"] != new["pages"] for old, new in zip(matched, feedback)),
                dense_fallbacks=sum(r["fallback_bytes"] > 0 for r in feedback))
        ablation = [(r, r["gain_ablation"]) for r in selected if "gain_ablation" in r]
        if ablation:
            totals["frozen_gain_to_live"] = {
                mode: gain_effect([(live, frozen) for live, frozen in ablation
                                   if mode == "all" or frozen["packet_mode"] == mode])
                for mode in ("all", "two_head", "six_head", "inactive")
            }
        policies[name] = totals

    searches = [row["diagnostic"] for row in rows if row["diagnostic"]]
    counts = [search.get("saved_pages", 0) for search in searches]
    result = dict(groups=len(rows), policies=policies, comparisons=comparisons)
    for base, candidate in (("same_prefix_fixed", "switch"), ("same_prefix_fixed", "live"), ("switch", "live")):
        pair = [(record(row, base)["young_feedback"], record(row, candidate)["young_feedback"])
                for row in rows if "young_feedback" in record(row, base)]
        if pair:
            comparisons[f"{base}_to_{candidate}"]["young_feedback"] = dict(
                pages_saved=effect([len(b["pages"]) - len(c["pages"]) for b, c in pair]),
                bytes_saved=effect([b["charged"] - c["charged"] for b, c in pair]))
    if searches:
        result["offline_search"] = dict(groups=len(searches), checked=sum(r["tested"] for r in searches),
                                        pages_saved=effect(counts), named_bytes_saved=sum(counts) * PAGE_COST,
                                        witnesses=[
                                            dict(id=row["id"], **row["diagnostic"]) for row in rows
                                            if row["diagnostic"] and row["diagnostic"]["better"]
                                        ])
    if not breakdown:
        return result
    cases = defaultdict(list)
    for row in rows:
        cases[row["id"][0]].append(row)
    for baseline, candidate in COMPARISONS:
        key = f"{baseline}_to_{candidate}"
        prompt = [contrast(members, baseline, candidate) for members in cases.values()]
        pages = [item["pages_saved"] for item in prompt]
        bills = [item["bytes_saved"] for item in prompt]
        comparisons[key]["prompt_net_pages"] = effect([item["total"] for item in pages])
        comparisons[key]["prompt_net_bytes"] = effect([item["total"] for item in bills])
        comparisons[key]["prompts_with_any_saved_pages"] = sum(item["wins"] > 0 for item in pages)
        comparisons[key]["prompts_with_any_page_regression"] = sum(item["regressions"] > 0 for item in pages)
    result["prompt_ids"] = sorted(cases)
    return result


def check_fifth(rows, directory):
    counts = defaultdict(int)
    old = {}
    for profile in replay.ORIGINAL["layout"]:
        filename = f"checked-{profile.replace('/', '-')}.jsonl.gz"
        old.update({tuple(r["id"]): r for r in read(directory / filename)})

    for row in rows:
        before = old[tuple(row["id"])]
        assert (row["sha"], row["n"]) == (before["sha"], before["n"])
        for name, checked in row["policy"].items():
            if name == "switch":
                continue
            if name in ("same_prefix_fixed", "live"):
                source = {"same_prefix_fixed": "F_batch8", "live": "A_batch8"}[name]
            else:
                source = checked["method"]
            saved = before["pol"][source]
            pages = [j for wave in saved[-1] for j in wave["ids"]]
            assert checked["pages"] == pages, (row["id"], name, "named pages")
            assert checked["pressure"] == saved[6], (row["id"], name, "directed pressure")
            assert checked["charged"] == archived_charge(before, source, True, False), (
                row["id"], name, "charged bytes")
            counts[f"{row['profile']}/{name}"] += 1
    return dict(sorted(counts.items()))


def merge_rows(args):
    rows = [row for path in args.rows for row in read(path)]
    index = {tuple(row["id"]): row for row in rows}
    if len(index) != len(rows):
        raise ValueError("duplicate primary row")
    for path in args.overlays:
        for row in read(path):
            current = index.get(tuple(row["id"]))
            if current is None:
                rows.append(row)
                index[tuple(row["id"])] = row
            else:
                assert (current["sha"], current["n"]) == (row["sha"], row["n"])
                for name, guard in row["policy"].items():
                    policy = current["policy"][name]
                    assert (guard["pages"], guard["charged"], guard["pressure"]) == (
                        policy["pages"], policy["charged"], policy["pressure"])
                    for field in ("young_same_order", "young_feedback", "gain_ablation", "reference_error"):
                        if field in guard:
                            if field == "young_same_order":
                                policy.setdefault(field, {}).update(guard[field])
                            else:
                                policy[field] = guard[field]
    return sorted(rows, key=lambda row: row["i"])


def compact_touch(record):
    pages = record["pages"]
    ids_digest = sha256(b"".join(j.to_bytes(2, "little") for j in pages)).hexdigest()
    brief = dict(record, exact_pages=len(pages), ordered_id_sha256_le_u16=ids_digest)
    del brief["pages"]
    for field in ("young_feedback", "gain_ablation"):
        if field in record:
            brief[field] = compact_touch(record[field])
    return brief


def portfolio_envelope(rows, paths):
    """Post-replay stress control with one selected policy per workload."""
    if not paths:
        return {}
    active = {tuple(row["id"]): row for row in rows if row["profile"] == replay.FREEZE["active_profile"]}
    result = defaultdict(dict)
    selections = {}
    for path in paths:
        archived = read(path)
        assert set(active) == {tuple(row["id"]) for row in archived}
        assert all(active[tuple(row["id"])]["sha"] == row["sha"] for row in archived)
        for workload in ("pg19", "ruler"):
            members = [row for row in archived if row["id"][0].startswith(workload)]
            method, cost, per_query = best_portfolio(members, True, False, False)
            pages = sum(row["pol"][method][1] for row in members)
            layout = str(members[0]["direct"])
            result[workload][layout] = dict(method=method, charged_bytes=cost, pages=pages,
                                             per_query_hindsight_floor=per_query,
                                             methods=sum(name.startswith("F_") for name in members[0]["pol"]))
            for stress, commands, spill in (("free_fixed_commands", False, False), ("wide_state_spill", True, True)):
                label, charged, _ = best_portfolio(members, commands, spill, False)
                result[workload][layout][stress] = {"charged_bytes": charged, "method": label}
            selections[workload, layout] = {tuple(row["id"]): (row["pol"][method][1],
                archived_charge(row, method, True, False)) for row in members}
    for workload, data in result.items():
        cheapest = min(data, key=lambda layout: (data[layout]["charged_bytes"], int(layout)))
        layouts = tuple(data)
        pool = [row for row in active.values() if row["id"][0].startswith(workload)]
        best = data[cheapest]
        data["cheapest_layout"] = int(cheapest)
        data["savings_over_cheapest_bytes"] = {
            name: best["charged_bytes"] - sum(record(row, name)["charged"] for row in pool)
            for name in ("portfolio", *MATCHED)}
        data["savings_over_cheapest_pages"] = {
            name: best["pages"] - sum(len(record(row, name)["pages"]) for row in pool)
            for name in ("portfolio", *MATCHED)}
        for stress, pricing in (("free_fixed_commands", "equal"), ("wide_state_spill", "spill")):
            alt = min(layouts, key=lambda layout: (data[layout][stress]["charged_bytes"], int(layout)))
            saved = data[alt][stress]["charged_bytes"] - sum(priced(record(row, "live"), pricing, "live") for row in pool)
            data[f"{stress}_live_bytes_saved"] = int(saved)
        individual = selections[workload, cheapest]
        for name in MATCHED:
            prompt_deltas = defaultdict(lambda: [0, 0])
            query_pages, query_bytes = [], []
            for row in pool:
                old_pages, old_bytes = individual[tuple(row["id"])]
                issued = record(row, name)
                page_delta = old_pages - len(issued["pages"])
                byte_delta = old_bytes - issued["charged"]
                query_pages.append(page_delta)
                query_bytes.append(byte_delta)
                prompt_deltas[row["id"][0]][0] += page_delta
                prompt_deltas[row["id"][0]][1] += byte_delta
            data[f"cheapest_to_{name}"] = dict(pages_saved=effect(query_pages),
                bytes_saved=effect(query_bytes), by_prompt=dict(prompt_deltas))
    return dict(result)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=Path, nargs="+", required=True)
    parser.add_argument("--overlay", "--young", dest="overlays", type=Path, nargs="*", default=[],
                        help="merge additional guarded and ablation receipts")
    parser.add_argument("--verify-fifth", type=Path)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--portfolio-envelope", type=Path, nargs="*", default=[])
    parser.add_argument("--details", type=Path)
    args = parser.parse_args()

    rows = merge_rows(args)
    report = {"capture_manifest_sha256": args.manifest,
              "policy_freeze_sha256": sha256((replay.HERE / "freeze.json").read_bytes()).hexdigest()}
    if args.verify_fifth:
        report["archived_fifth_matches"] = check_fifth(rows, args.verify_fifth)
    workload = {}
    prompts = defaultdict(lambda: defaultdict(list))
    for row in rows:
        prompts[row["id"][0]][row["profile"]].append(row)
    for label in ("pooled", "pg19", "ruler"):
        by_workload = [row for row in rows if label == "pooled" or row["id"][0].startswith(label)]
        workload[label] = {
            profile: aggregate([r for r in by_workload if profile == "all" or r["profile"] == profile])
            for profile in ("all", *replay.ORIGINAL["layout"])
            if any(profile == "all" or r["profile"] == profile for r in by_workload)
        }
    report["workloads"] = workload
    if args.portfolio_envelope:
        report["post_replay_fixed_envelope"] = portfolio_envelope(rows, args.portfolio_envelope)
    report["prompts"] = {prompt: {profile: aggregate(members, False)
                                 for profile, members in sorted(cases.items())}
                         for prompt, cases in sorted(prompts.items())}
    if args.details:
        with args.details.open("wb") as binary:
            with gzip.GzipFile(filename="", mode="wb", fileobj=binary, compresslevel=9, mtime=0) as sink:
                for row in rows:
                    result = dict(row, policy={name: compact_touch(rec) for name, rec in row["policy"].items()})
                    sink.write((json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n").encode())
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
