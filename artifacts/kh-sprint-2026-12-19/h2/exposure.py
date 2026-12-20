"""Reconstruct prior parent use and rerun the MLP gates by historical cohort.

Check the independent source replay, archived lists and batch hashes.
Use replay_schedule.py to regenerate schedule.json from the public corpora.
"""
import gzip
import json
import random
from fractions import Fraction
from hashlib import sha256

from verify import HERE, ROWS, SCRIPTS, calibration, cell, digest, inputs, read_site, require

ART = HERE.parents[1]
OLD = ART / "qualia-sprint-2026-12/h2"
DOMAINS = ("prose", "code")


def load(path):
    return json.loads(path.read_bytes())


def seeded_order(meta, replay):
    """Restore the one omitted ID, then check sorted and shuffled order."""
    omitted, kept = replay["omitted_and_kept"]
    order = {}
    for d, seed in zip(DOMAINS, (20261129, 20261130)):
        captured = [i for _, domain, i, _ in meta["parents"] if domain == d]
        if d == "prose":
            pool = [f"wikitext2/train/article-{i:03d}" for i in range(600)]
        else:
            require(omitted not in captured and kept in captured, "repeated code window")
            pool = sorted(captured + [omitted])
        random.Random(seed).shuffle(pool)
        require([i for i in pool if i != omitted] == captured, d + " permutation")
        order[d] = pool
    ranks = tuple(order["code"].index(i) for i in (omitted, kept))
    require(ranks == (104, 71), "both duplicate inputs were in original validation")
    print("Omitted and kept CPython ranks (zero-based)", *ranks, "in original validation")
    return order


def batch_hash(archive, key, rows):
    """Recreate the historical JSON lines, including field order and parent IDs."""
    h = sha256()
    scores = archive["cohorts"][key]["scores"]
    for i in range(0, len(rows), 12):
        batch = scores[i:i+12]
        values = {arm: {archive["fields"][j]: [r[k][j] for r in batch]
                        for j in (0, 2, 3, 1)} for k, arm in enumerate(archive["arms"])}
        record = {"doc_ids": [doc for _, doc in rows[i:i+12]], "scores": values}
        h.update((json.dumps(record, allow_nan=False) + "\n").encode())
    return h.hexdigest()


def history(meta):
    lines = (OLD / "SHA256SUMS").read_text().splitlines()
    pins = {name: h for h, name in (line.split() for line in lines)}
    for name in ("summary.json", "scores.json.gz", "runners/hybrid/policy.json",
                 "runners/hybrid/prepare_cohort.py", "runners/source-shift/protocol.json",
                 "runners/expanded-holdout/protocol.json", "runners/expanded-holdout/prepare.py"):
        require(digest(OLD / name) == pins[name], name)
    # Sampler pins from hybrid/prepare_cohort.py, shared with expanded-holdout/prepare.py.
    require(meta["sources"]["capture_hadamard_corpus.py"] ==
            "81dd5c29d8d3f53644c466d9419f049d05d74a5648a35c519bebbd7d451e6133", "original sampler")
    require(digest(SCRIPTS / "capture_hadamard_fresh_test.py") ==
            "3d38a6136bc708ca9281623fcf84d36139012174bd15707cc16f760ad1ebe354", "fresh sampler")
    original = load(ART / "hadamard_qwen_a4_measurements.json")
    fixed = load(ART / "hadamard_qwen_fixed90_matched.json")
    model = load(ART / "hadamard_qwen_comparison_model.json")
    policy = load(OLD / "runners/hybrid/policy.json")
    protocol = load(OLD / "runners/expanded-holdout/protocol.json")
    prior = load(OLD / "runners/source-shift/protocol.json")["prior_counts"]
    require(prior == {"parents": 1262, "windows": 1261, "model_inputs": 1261}, "prior counts")
    pair = {"original": original["fixture_sha256"], "fresh": model["fresh_sha256"]}
    require(fixed["alpha"] == 0.9 and fixed["fresh_documents_per_domain"] == 96 and
            pair in policy["prior_cohort_archive_sha256"] and
            all(fixed[k + "_sha256"] == v for k, v in pair.items()), "old fixture pair")
    require(protocol["eligible_parents"] == meta["pools"], "different parent pools")
    replay = load(HERE / "schedule.json")
    require(replay["capture"] == digest(HERE / "capture.json") and
            replay["windows_sha256"] == meta["windows_sha256"], "source replay")
    for k, pin in [("additional", "prior_additional_content_sha256"), ("expanded", "content_sha256")]:
        require(replay["content_sha256"][k] == protocol[pin], k + " reconstructed windows")
    order = seeded_order(meta, replay)

    # split_documents takes 24/96/96. With all later inputs distinct, two
    # calls to select_fresh take 96 each, then expanded takes every remainder.
    def cohort(name, start, stop):
        rows = [(d, i) for d in DOMAINS for i in order[d][start:stop]]
        ids = json.dumps([i for _, i in rows], separators=(",", ":")).encode()
        require(sha256(ids).hexdigest() == replay["ids_sha256"][name], name + " schedule")
        return [(d, i) for d, i in rows if i != replay["omitted_and_kept"][0]]

    cal = [(d, i) for s, d, i, _ in meta["parents"] if s == "cal"]
    tests = [(d, i) for s, d, i, _ in meta["parents"] if s == "test"]
    require(cohort("cal", 0, 24) == cal, "calibration mismatch")
    for split in ("model_validation", "model_test"):
        require(all(original[split][d]["documents"] == 96 for d in DOMAINS), split)
    validation, test = cohort("validation", 24, 120), cohort("test", 120, 216)
    manifest = ART / "tc_spark_public_trace_manifest.json"
    require(digest(manifest) == "270d42802950ea074b99feefb972e839a90e7789e24af32f271dd90d23236145",
            "old public trace IDs")
    files = load(manifest)["files"]
    for domain in DOMAINS:
        candidates = files[f"head_public_{domain}.npz"]["metadata"]["candidate_documents"]
        require([doc for doc, _, _ in candidates] == [i for d, i in test if d == domain], "old test IDs")
    fresh = cohort("fixed", 216, 312)
    additional = cohort("additional", 312, 408)
    expanded = cohort("expanded", 408, None)
    require(fresh == [(r["domain"], r["doc_id"]) for r in model["documents"]], "fixed-clip IDs")
    reserved = cal + validation + test + fresh + additional
    require(len(reserved) == protocol["reserved_distinct_windows"] == 815 and
            len(reserved) + 1 == protocol["reserved_parent_ids"] == 816, "reservations")

    receipt = load(OLD / "summary.json")["raw_normalization"]
    with gzip.open(OLD / "scores.json.gz") as stream:
        archive = json.load(stream)
    for key, rows, pin in [
        ("additional_cpu", additional, "prior_additional_content_sha256"),
        ("additional_a100", additional, "prior_additional_content_sha256"),
        ("expanded_a100", expanded, "content_sha256"),
    ]:
        require(receipt[key]["content_sha256"] == protocol[pin], key + " schedule pin")
        cohort_data = archive["cohorts"][key]
        require(cohort_data["domains"] == [d for d, _ in rows] and
                len(cohort_data["scores"]) == len(rows), key + " domain order or row count")
        require(batch_hash(archive, key, rows) == receipt[key]["batches_sha256"], key + " ordered IDs")

    seen, groups = set(), {}
    for name, rows, expected in [
        ("validation", validation, (96, 95)), ("test", test, (96, 96)),
        ("fixed-clip", fresh, (96, 96)), ("additional", additional, (96, 96)),
        ("expanded", expanded, (192, 254)),
    ]:
        counts = tuple(sum(d == domain for d, _ in rows) for domain in DOMAINS)
        require(counts == expected and seen.isdisjoint(rows), name)
        seen.update(rows)
        groups[name] = set(rows)
        print(name, "prose/code", *counts, "total", len(rows))
    require(seen == set(tests) and seen.isdisjoint(cal) and len(seen) == 1213, "coverage")
    print("Prior use", len(seen), "unused", len(set(tests) - seen),
          "calibration overlap", len(seen.intersection(cal)))
    return tests, groups


def original_articles(methods, tests, ref, scores, ix):
    rank = (99 * len(ix) + 99) // 100
    require((len(ix), rank) == (1152, 1141), "nearest rank")
    print("Post hoc original prose test, layer 12 MLP, nearest rank", rank, "of", len(ix))
    # Compare ratios of exact binary64 values. Only the display is rounded.
    p99 = {m: sorted((Fraction(v[j]) / Fraction(ref[j]), j) for j in ix)[rank - 1]
           for m, v in scores.items()}
    ours = p99[methods["dyadic"]][0]
    failed = set()
    print("arm or draws/seed   p99 (%)     dyadic/arm    parent and position")
    for label, mask in methods.items():
        value, j = p99[mask]
        if 50 * ours > 51 * value:
            failed.add(label)
        print(f"{label:18} {float(100*value):.9f} {float(ours/value):.10f}",
              tests[j // ROWS][1], 48 + j % ROWS, "FAIL" if label in failed else "")
    require(failed == {"plain", "2/257283", "2/282661", "2/308081", "3/308081"}, "p99 regressions")
    require(methods["2/308081"] == methods["3/308081"] == min(p99, key=p99.get), "worst mask")
    print("Above 1.02", len(failed), "of 19 comparisons,",
          len({methods[k] for k in failed}), "distinct masks")


def tail(fit, tests, groups):
    """Post hoc partition only. Keep all original winners and the same gates."""
    info, methods = calibration("mlp", fit["banks"]["mlp"])
    require(info["brackets"] == [2, 3] and len(methods) == 20, "comparators")
    failures = {}
    with gzip.open(HERE / "scores.jsonl.gz") as stream:
        for site, layer in [(1, 12), (3, 4)]:
            ref, scores = read_site(stream, site, set(methods.values()))
            for name, members in groups.items():
                for domain in DOMAINS:
                    key = (name, layer, domain)
                    ix = [j*ROWS+t for j, doc in enumerate(tests)
                          if doc in members and doc[0] == domain for t in range(ROWS)]
                    if key == ("test", 12, "prose"):
                        original_articles(methods, tests, ref, scores, ix)
                    result = cell([ref[i] for i in ix],
                                  {m: [v[i] for i in ix] for m, v in scores.items()}, methods)
                    pairs = result["paired"]
                    require(not result["failed_absolute"] and len(pairs) == 19, key)
                    require(all(p["failed"] in ([], ["p99"]) and p["parents_above_10pct"] == 0
                                for p in pairs.values()), key)
                    count = sum(bool(p["failed"]) for p in pairs.values())
                    if count:
                        failures[key] = count
                    worst = max(pairs, key=lambda k: pairs[k]["p99_ratio"])
                    print(*key, "parents", result["parents"], "max SSE ratio",
                          max(p["sse_ratio"] for p in pairs.values()), "max p99 ratio",
                          pairs[worst]["p99_ratio"], "against", worst, "failures", count)
    require(failures == {
        ("validation", 4, "prose"): 3, ("validation", 4, "code"): 1,
        ("test", 12, "prose"): 5, ("test", 12, "code"): 4, ("test", 4, "prose"): 1,
        ("additional", 4, "prose"): 2, ("additional", 4, "code"): 2,
    }, "post hoc gate failures")
    print("Post hoc MLP p99 failures", len(failures), "of 20 cells,", sum(failures.values()), "of 380 comparisons")


if __name__ == "__main__":
    capture, fit = inputs()
    links = load(HERE / "all_outputs.json")
    for key, name in (("capture", "capture.json"), ("fit", "fit.json"), ("scores", "scores.jsonl.gz")):
        require(links[key] == digest(HERE / name), key)
    tail(fit, *history(capture))
