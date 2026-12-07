"""Recompute the published numerical comparisons from trial and native receipts."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path


def read(path):
    return json.loads(path.read_bytes())


def p95(values):
    return sorted(values)[(95*len(values)-1)//100]


def call_delta(call):
    return call["staged_centered"] - call["best_complete_keys"]


def summarize(doc, native):
    case = doc["case"]
    source = native["results"][case]
    assert doc["inputs_sha256"] == source["input_file_sha256"]
    calls, writes = doc["calls"], doc["writes"]
    slot = "large" if doc["slots"] == 16384 else "capped"
    if doc.get("fixed_prefix"):
        raw_writer = sum(source["totals"][slot]["prefill_writer"].values()) + 1152*len(source["calls"])
    else:
        raw_writer = sum(source["totals"][slot]["total_writer"].values())
    common_writer = raw_writer + sum(w[k] for w in writes for k in ("source_read", "norms", "descriptor", "packed_values"))
    assert common_writer == doc["results"]["common_writer"]
    exact_total = common_writer + sum(w["exact_key_bank"] for w in writes)
    stage_total = common_writer + sum(w["staged_key_bank"] + w.get("extra_group1_eager_traffic", 0) for w in writes)
    old_pool = source["calls"][0]["dense_bytes"] // 1024 - source["calls"][0]["dictionary"][slot]["raw_tail_bytes"] // 1024
    lifetimes = []
    running = 0
    losses = []
    by_pool = {}
    certified = []
    aud_err = []
    legacy_wins = packed_reads = 0
    for call in calls:
        n, pool, off = (call[k] for k in ("n", "pool", "offset"))
        growing = source["calls"][off]["dictionary"][slot]
        assert n-1 == call["position"] == source["calls"][off]["position"]
        nraw = n - pool
        if doc.get("fixed_prefix"):
            assert pool == old_pool
        else:
            assert nraw*1024 == growing["raw_tail_bytes"]
            assert call["spill"]*1024 == growing["spill_query_bytes"]
        assert all(value % 128 == 0 for value in (call["common"], call["staged_centered"], call["best_complete_keys"]))
        active_writes = [w for w in writes if w["visible"] <= n]
        assert call["common"] == 128*(1+len(active_writes)) + pool*2 + 1024*(nraw+call["spill"])
        norms = sum(w["norms"] for w in active_writes)
        left, right = call["groups"]
        for key, paths in (("exact_centered", ("centered", "centered")),
                           ("exact_legacy", ("legacy", "legacy")),
                           ("staged_centered", ("centered", "staged"))):
            gs = [g.get(path) for g, path in zip((left, right), paths)]
            if not all(gs):
                assert key not in call
                continue
            assembled = call["common"] + norms + sum(g[k] for g in gs for k in ("key_bytes", "v_bytes", "fallback_bytes"))
            assert call[key] == assembled
            for g in gs:
                assert len(g["bound"]) == len(g["observed"]) == 6
                assert all(0 <= err <= b + 1e-13 and 0 <= b <= .05 for err, b in zip(g["observed"], g["bound"]))
                certified.extend(g["bound"])
                aud_err.extend(g["observed"])
        assert call["best_complete_keys"] == min(call.get("exact_legacy", float("inf")), call["exact_centered"])
        legacy_wins += call["best_complete_keys"] < call["exact_centered"]
        packed_reads += sum(g.get("legacy", {}).get("value_policy") == "complete_packed" for g in call["groups"])
        opened = right["staged"]["opened"]
        pages = right["staged"]["pages"]
        assert opened <= pages and right["staged"]["residual"] == opened*128
        delta = call_delta(call)
        running += delta
        cumulative = running + sum(w["staged_key_bank"] + w.get("extra_group1_eager_traffic", 0) - w["exact_key_bank"]
                                   for w in active_writes)
        lifetimes.append(dict(offset=off, n=n, pool=pool, cumulative_delta_bytes=cumulative, warm_delta_bytes=delta))
        by_pool.setdefault(pool, []).append(delta)
        if delta >= 0:
            losses.append(dict(offset=off, n=n, pool=pool, delta=delta,
                               net_key_saving=right["centered"]["key_bytes"]-right["staged"]["key_bytes"],
                               extra_v_bytes=right["staged"]["v_bytes"]-right["centered"]["v_bytes"],
                               opened=opened, pages=pages))
        exact_total += call["best_complete_keys"]
        stage_total += call["staged_centered"]
    assert dict(staged=stage_total, complete=exact_total) == doc["results"]["lifetime"]
    paired_p95 = p95([call_delta(c) for c in calls])
    assert paired_p95 == doc["results"]["p95_delta_bytes"]
    discarded_packed = sum(w["packed_values"] for w in writes)
    assert not packed_reads and not legacy_wins  # Enables omission from both arms for this observed packet.
    return dict(
        raw_writer_bytes=raw_writer, prefill_raw_writer_bytes=sum(source["totals"][slot]["prefill_writer"].values()),
        stage_lifetime_without_unused_packed_v=stage_total-discarded_packed,
        exact_lifetime_without_unused_packed_v=exact_total-discarded_packed,
        hypothetical_unused_packed_v_bytes=discarded_packed,
        original_report=doc["results"], losses=losses, min_delta=min(map(call_delta, calls)),
        max_delta=max(map(call_delta, calls)), paired_p95_bytes=paired_p95,
        paired_p95_percentage_points=p95([100*call_delta(c)/(1024*c["n"]) for c in calls]),
        paired_p95_calls=[c["offset"] for c in calls if call_delta(c) == paired_p95],
        exact_marginal_p95_percentage=p95([100*c["best_complete_keys"]/(1024*c["n"]) for c in calls]),
        staged_marginal_p95_percentage=p95([100*c["staged_centered"]/(1024*c["n"]) for c in calls]),
        residual_lines_opened_range=[min(c["groups"][1]["staged"]["opened"] for c in calls),
                                     max(c["groups"][1]["staged"]["opened"] for c in calls)],
        residual_lines_unread_range=[min(c["groups"][1]["staged"]["pages"]-c["groups"][1]["staged"]["opened"] for c in calls),
                                     max(c["groups"][1]["staged"]["pages"]-c["groups"][1]["staged"]["opened"] for c in calls)],
        selected_group1_value_classes_range=[min(c["groups"][1]["staged"]["v_bytes"]//256 for c in calls),
                                             max(c["groups"][1]["staged"]["v_bytes"]//256 for c in calls)],
        per_pool=[dict(pool=pool, calls=len(items), wins=sum(d < 0 for d in items), p95=p95(items), net=sum(items))
                  for pool, items in by_pool.items()],
        lifetimes=lifetimes, max_bound=max(certified), max_observed=max(aud_err),
    )


def older_round(root, reference):
    development ="artifacts/kv-cache-reuse/centered-regions/planes-centered-development.json.gz"
    published = json.loads(gzip.decompress((root / development).read_bytes()))
    old = next(h for h in published["histories"] if h["id"] == reference["case"].split(":", 1)[1])
    anchors = []
    for row in old["calls"]:
        off = row["offset"]
        new = reference["calls"][off]
        if old["pool"] != new["pool"]:
            continue
        for g, leg in enumerate(row["methods"]["full"]["groups"]):
            got = new["groups"][g]["centered"]
            assert got["output_sha256"] == leg["output_sha256"]
            assert got["bound"] == leg["bound"]
            assert got["key_bytes"] == leg["components"]["keys"]
            assert got["v_bytes"] == leg["components"]["values"]
        leg = row["methods"]["staged"]["groups"][1]
        got = new["groups"][1]["staged"]
        assert got["output_sha256"] == leg["output_sha256"]
        assert got["bound"] == leg["bound"]
        assert all(got[k] == leg["components"][v]
                   for k, v in (("coarse","coarse_keys"), ("residual","residual_keys"), ("v_bytes","values")))
        anchors.append(off)
    return anchors


def main(args):
    published_path = args.repo / "artifacts/kv-cache-reuse/growing-layer0/evidence.json.gz"
    original = json.loads(gzip.decompress(published_path.read_bytes()))
    report = dict(source_receipt_sha256=sha256(published_path.read_bytes()).hexdigest(), trials={})
    raw = {}
    for trial in sorted(args.packet.glob("trial-*.json")):
        doc = read(trial)
        if len(doc["calls"]) != doc["results"]["total_calls"]:
            continue
        raw[trial.stem] = doc
        report["trials"][trial.stem] = summarize(doc, original)
    report["static_development_anchors"] = older_round(args.repo, raw["trial-archive-full"])
    for name in ("archive", "pg"):
        draft = read(args.packet / f"scratch-{name}-replay.json")
        expected = raw[f"trial-{name}-full"]
        assert all(call == expected["calls"][call["offset"]] for call in draft["calls"])
    q = read(args.packet / "queries/queries.json")
    for name, pins in q["cases"].items():
        orig = original["results"][name]
        pins["native_operands_sha256_le_u16"] = orig["operand_sha256_le_u16"]
        pins["tokens_sha256_le_u32"] = orig["token_sha256_le_u32"]
        qpath = args.packet / "queries" / (name.replace(":", "-", 1) + "-q.npz")
        assert sha256(qpath.read_bytes()).hexdigest() == pins["serialized_sha256"]
    report["operand_pins"] = q
    case = raw["trial-archive-full"]["calls"][14]
    reconsider = case["groups"][1]["staged"]
    report["archive_retry"] = dict(
        untouched_residual_lines=reconsider["pages"]-reconsider["opened"],
        unpaid_group1_values=case["classes"]-reconsider["v_bytes"]//256,
        resident_completion_extra_bytes=128*(reconsider["pages"]-reconsider["opened"]) +
          256*case["classes"]-reconsider["v_bytes"],
        **case["forced_retry"])
    args.output.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("repo", "packet", "output"):
        parser.add_argument(arg, type=Path)
    main(parser.parse_args())
