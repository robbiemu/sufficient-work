"""Independent numerical replay for the retained Pythia panel kernels."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb, isclose, sqrt
import os
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np

try:
    from night_guard import poll
except ModuleNotFoundError as error:
    if error.name != "night_guard":
        raise

    def poll():
        pass


MANIFEST = "eab0d854484a633bf3daa6cea9ea6d89d7f4c33ac2d0fa5fe7b41084b00bc0d6"
KINDS = ("easy", "challenge", "openbook", "hellaswag")
LOSSES = ("letter", "text")
QUERIES = ("single", "average")
BRANCHES = tuple(f"{part}{i}" for i in range(6) for part in ("attn", "mlp"))
GROUPS = ("head", "embedding", "final", *BRANCHES)
PROXIES = {"head": ("head",), "last": ("head", "attn5"),
           "attention45": ("head", "attn4", "attn5"),
           "blocks45": ("head", "attn4", "mlp4", "attn5", "mlp5"),
           "omit45": tuple(x for x in GROUPS if x not in ("attn4", "attn5"))}
STRATA = {"recall": (9, 22), "exact": (16, 46), "direction": (16, 46),
          "thinned": (16, 16)}
AUDIT_IDS = [0, 1, 16, 63, 64, 65, 66, 67]
FIELDS = ("tau", "overlap", "active_cos", "intact_cos", "new_vs_full_tau",
          "new_vs_full_overlap", "new_vs_full_cos", "active_raw", "intact_raw",
          "new_vs_full_raw")
SAMPLE = ("challenge0-letter", "easy2-letter", "openbook7-text")
PAIRS = np.triu_indices(64, 1)


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as stream:
        return json.load(stream)


def agree(got, saved, where):
    if isinstance(saved, dict):
        assert set(got) == set(saved), (where, set(got) ^ set(saved))
        for key in saved:
            agree(got[key], saved[key], f"{where}/{key}")
    elif isinstance(saved, list):
        assert len(got) == len(saved), (where, len(got), len(saved))
        for i, (a, b) in enumerate(zip(got, saved, strict=True)):
            agree(a, b, f"{where}/{i}")
    elif isinstance(saved, float):
        assert isclose(got, saved, rel_tol=3e-10, abs_tol=1e-11), (where, got, saved)
    else:
        assert got == saved, (where, got, saved)


def unpack(packed, n):
    # A packed row starts with its diagonal and ends in column n-1.
    out = np.empty((len(GROUPS), n, n))
    arrays = np.asarray(packed, dtype=float)
    assert arrays.shape == (len(GROUPS), n * (n + 1) // 2)
    offset = 0
    for i in range(n):
        end = offset + n - i
        out[:, i, i:] = arrays[:, offset:end]
        out[:, i:, i] = arrays[:, offset:end]
        offset = end
    assert np.isfinite(out).all()
    return dict(zip(GROUPS, out, strict=True))


def table(path, tag, receipt_codes, stop=None):
    z = read(path)
    assert f"{z['key']}-{z['loss']}" == tag and z["stop"] == stop
    assert z["ids"] == list(range(68)) and tuple(z["groups"]) == GROUPS
    assert len(z["losses"]) == 68 and all(np.isfinite(z["losses"]))
    agree(z["code"], receipt_codes, tag + "/code")
    return z, unpack(z["grams"], 68)


def projection(tables, groups):
    return sum(tables[group] for group in groups)


def rank(values):
    # The stable order of an exact tie is the input candidate index.
    return np.argsort(-np.asarray(values), kind="stable").tolist()


def distance(order, reference, pair_indices=PAIRS):
    pos = {candidate: i for i, candidate in enumerate(reference)}
    assert len(pos) == len(reference) == len(order)
    keys = np.array([pos[candidate] for candidate in order])
    left, right = pair_indices
    return int(np.count_nonzero(keys[left] > keys[right]))


class Metric:
    def __init__(self, gram):
        self.g = gram
        self.raw = gram[:64, :64]
        self.center = (self.raw - self.raw.mean(axis=1)[:, None]
                       - self.raw.mean(axis=0)[None, :] + self.raw.mean())

    def ranking(self, query):
        weights = np.zeros(4)
        if query == "single":
            weights[0] = 1
        else:
            assert query == "average"
            weights[:] = .25
        q2 = weights @ self.g[64:, 64:] @ weights
        lengths = self.raw.diagonal()
        assert q2 > 0 and np.all(lengths > 0)
        scores = self.g[:64, 64:] @ weights / (np.sqrt(lengths) * sqrt(q2))
        return rank(scores), 64 - len(set(scores))

    @staticmethod
    def dot(kernel, a, b):
        return float(kernel[np.ix_(a[:16], b[:16])].sum())

    def cosine(self, kernel, a, b):
        aa, bb = self.dot(kernel, a, a), self.dot(kernel, b, b)
        if min(aa, bb) <= 0:
            return None
        return max(-1., min(1., self.dot(kernel, a, b) / sqrt(aa * bb)))

    def targets(self, a, b):
        d = distance(a, b)
        common = len(set(a[:16]) & set(b[:16]))
        return {"m": d, "tau": (comb(64, 2) - 2*d) / comb(64, 2),
                "overlap": common, "perfect": common == 16,
                "cos": self.cosine(self.center, a, b), "raw": self.cosine(self.raw, a, b)}


def clean_probability(order, insiders, s, t):
    # Partition by the highest-ranked sampled outsider. The possible insiders
    # precede it. The other t-1 outsiders follow it.
    seen_in = 0
    remaining_out = 48
    count = 0
    for candidate in order:
        if candidate in insiders:
            seen_in += 1
        else:
            remaining_out -= 1
            count += comb(seen_in, s) * comb(remaining_out, t-1)
    return Fraction(count, comb(16, s) * comb(48, t))


def decisions(proxy, full, targets, draw, visible):
    insiders = set(proxy[:16])
    fr = {c: i for i, c in enumerate(full)}
    pr = {c: i for i, c in enumerate(proxy)}
    sample = draw["kendall"][:32]
    bad_pairs = sum((fr[i] < fr[j]) != (pr[i] < pr[j]) for i, j in combinations(sample, 2))
    good = targets["tau"] >= .5
    passed = bad_pairs <= 48
    stats = {"kendall": dict(sample=sample, approved=passed, good=good,
                              wrong=passed and not good, full=32 if passed else 64)}
    for name, (s, t) in STRATA.items():
        priorities = draw["exact" if name == "direction" else name]
        si = [x for x in priorities if x in insiders][:s]
        so = [x for x in priorities if x not in insiders][:t]
        assert len(set(si + so)) == s + t
        passed = max(fr[c] for c in si) < min(fr[c] for c in so)
        probability = clean_probability(full, insiders, s, t)
        if name == "recall":
            good = targets["overlap"] >= 12
        elif name == "exact":
            good = targets["perfect"]
        else:
            good = targets["cos"] is not None and targets["cos"] >= .8
            passed = passed and visible
            if not visible:
                probability = Fraction(0)
        if name == "thinned":
            passed = passed and draw["coin"] in (0, 1, 2)
            probability *= Fraction(3, 40)
        if not good:
            assert probability <= Fraction(1, 20)
        stats[name] = dict(sample=si + so, approved=passed, good=good,
                           wrong=passed and not good, full=s+t if passed else 64,
                           probability=str(probability))
    return stats, bad_pairs


def controls(rows, q, head, full, metric):
    query = rows[64:65] if q == "single" else rows[64:]
    candidates = rows[:64]
    labels = [z["label"] for z in candidates]
    keys = {"letter": [sum(x == y["label"] for y in query) for x in labels],
            "length": [-sum(abs(min(6, x["answer_tokens"]) - min(6, y["answer_tokens"]))
                            for y in query) for x in candidates]}
    if q == "average":
        assert keys["letter"] == [1] * 64
    output = {}
    orders = {"head": head, "full": full}
    for key, scores in keys.items():
        control = rank(scores)
        output[key] = {m: metric.targets(control, r) for m, r in orders.items()}
    output["first_letter"] = {
        m: sum(labels[i] == rows[64]["label"] for i in r[:16]) for m, r in orders.items()}
    hpos = dict(zip(head, range(64)))
    fpos = dict(zip(full, range(64)))
    cells = [[0, 0], [0, 0]]
    for i, j in combinations(range(64), 2):
        apart = (hpos[i] < hpos[j]) != (fpos[i] < fpos[j])
        cells[labels[i] == labels[j]][apart] += 1
    assert sum(cells[0]) == 1536 and sum(cells[1]) == 480
    output["different_same_by_agreed_reversed"] = cells
    return output


def mechanisms():
    for mask in range(64):
        yield f"mask{mask:02}", ("head", "embedding", "final", *(
            part for part in BRANCHES if mask & (1 << int(part[-1]))))
    for kind in ("attn", "mlp", "embedding", "final"):
        yield "drop-" + kind, tuple(p for p in GROUPS if not p.startswith(kind))
    yield "readout", ("head",)
    yield "readout-final", ("head", "final")
    for j in range(1, 7):
        yield f"bottom{j}", ("head", *(p for p in BRANCHES if int(p[-1]) < j))
        yield f"top{j}", ("head", *(p for p in BRANCHES if int(p[-1]) >= 6-j))


def mechanism_fields(active, full_metric, head, full, q):
    changed, _ = active.ranking(q)
    left = active.targets(head, changed)
    right = full_metric.targets(changed, full)
    return [left["tau"], left["overlap"], left["cos"],
            full_metric.cosine(full_metric.center, head, changed),
            right["tau"], right["overlap"], right["cos"], left["raw"],
            full_metric.cosine(full_metric.raw, head, changed), right["raw"]]


def block_orders():
    paths = list(permutations(range(6)))
    before = np.zeros((len(paths), 6), dtype=int)
    after = before.copy()
    for row, path in enumerate(paths):
        m = 0
        for i in path:
            before[row, i] = m
            m |= 1 << i
            after[row, i] = m
    return before, after


def shapley(measured, before, after):
    value = np.array([measured[f"mask{m:02}"] for m in range(64)], dtype=float)
    changes = (value[after] - value[before]).mean(axis=0).T
    return [None if np.isnan(col).any() else col.tolist() for col in changes]


def design(meta, draws, pins, public_files):
    prepared_hashes = set()
    all_draws = set()
    for kind in ("dev", *KINDS):
        count = 2 if kind == "dev" else 8
        panels = [meta[kind+str(i)] for i in range(count)]
        raw = [z for panel in panels for z in panel["rows"]]
        assert all(1 <= z["n"] <= 48 and z["answer_tokens"] > 0 and z["truncated"] >= 0
                   and (not z["truncated"] or z["n"] == 48) for z in raw)
        for i, panel in enumerate(panels):
            assert len(panel["rows"]) == 68 and len(panel["sha256"]) == 64
            assert panel["sha256"] not in prepared_hashes
            prepared_hashes.add(panel["sha256"])
            for role in (panel["rows"][:64], panel["rows"][64:]):
                assert [r["label"] for r in role] == [(i+j) % 4 for j in range(len(role))]
            for loss in LOSSES:
                for q in QUERIES:
                    name = f"{kind}{i}-{loss}-{q}"
                    all_draws.add(name)
                    draw = draws[name]
                    assert set(draw) == {"kendall", "exact", "recall", "thinned", "coin"}
                    assert draw["coin"] in range(40)
                    for method in ("kendall", "exact", "recall", "thinned"):
                        assert sorted(draw[method]) == list(range(64))
        for split, ids in (("train", slice(0, 64)), ("validation", slice(64, None))):
            kept = [z["index"] for panel in panels for z in panel["rows"][ids]]
            receipt = meta[f"{kind}-{split}"]
            assert len(set(kept)) == len(kept) == receipt["chosen"]
            priority = sorted(range(receipt["total"]), key=lambda j:
                              sha256(f"sufficient-work-v1|{kind}|{split}|{j}".encode()).digest())
            selected = set(kept)
            assert [j for j in priority if j in selected] == kept
            assert priority.index(kept[-1]) + 1 == sum(
                v for k, v in receipt.items() if k != "total")
        if kind != "dev":
            print("inputs", kind, "total/cropped/cropped-choice-tie/multitoken/text-over-six",
                  len(raw), sum(z["truncated"] > 0 for z in raw),
                  sum(z["cropped_choice_tie"] for z in raw), sum(z["answer_tokens"] > 1 for z in raw),
                  sum(z["answer_tokens"] > 6 for z in raw))
    assert all_draws == set(draws)
    directories = {"EleutherAI/pythia-70m-deduped": "checkpoint", "allenai/sciq": "sciq",
                   "allenai/ai2_arc": "ai2_arc", "allenai/openbookqa": "openbookqa",
                   "Rowan/hellaswag": "hellaswag"}
    nfiles = 0
    for source, record in pins.items():
        assert len(record["revision"]) == 40
        for filename, (size, digest) in record["files"].items():
            actual_size, actual_hash = public_files["inputs/"+directories[source]+"/"+filename]
            assert size == actual_size and (digest == "-" or digest == actual_hash)
            nfiles += 1
    assert len(public_files) == nfiles == 15
    print("design", len(prepared_hashes), "panel receipts,", len(all_draws),
          "priority sets and", nfiles, "source file identities")


def direct_audit(rec, matrices, maxima):
    audit = rec["audit"]
    if not audit:
        return None
    assert audit["ids"] == AUDIT_IDS and [rec["losses"][j] for j in AUDIT_IDS] == audit["losses"]
    direct = unpack(audit["direct"], 8)
    result = {}
    for name, groups in (("head", ("head",)), ("full", GROUPS), ("attention45", PROXIES["attention45"])):
        ref = projection(matrices, groups)[np.ix_(AUDIT_IDS, AUDIT_IDS)]
        delta = abs(projection(direct, groups) - ref) / np.sqrt(np.outer(ref.diagonal(), ref.diagonal()))
        worst = float(delta.max())
        maxima[name] = max(maxima[name], worst)
        if name == "attention45":
            continue
        agree({"all": worst, "diag": float(delta.diagonal().max())},
              audit["errors"][name], "direct/"+name)
        result[name] = dict(all=worst, candidate_length=float(delta.diagonal()[:4].max()),
                            query_gram=float(delta[4:, 4:].max()), dots=float(delta[:4, 4:].max()),
                            passes=worst <= 1/1024)
    return result


def inspect(tag, grams, tables, draws, meta, receipt_codes, maxima, before, after, counts):
    name, loss = tag.split("-")
    rec, matrices = table(grams / (tag+".json.gz"), tag, receipt_codes)
    audit = direct_audit(rec, matrices, maxima)
    assert bool(audit) == name.endswith("0")
    metric = Metric(projection(matrices, GROUPS))
    energy = np.array([x[:64, :64].trace() for x in matrices.values()])
    center = np.array([Metric(x).center.trace() for x in matrices.values()])
    assert min(center) >= 0
    agree(dict(raw=(energy/energy.sum()).tolist(), center=(center/center.sum()).tolist()),
          tables["attention"]["energy"][tag], tag+"/energy")
    stops = {}
    if name.endswith("0"):
        for stop in ("mlp", "attn"):
            z, altered = table(grams / (tag+"-"+stop+".json.gz"), tag, receipt_codes, stop)
            assert z["losses"] == rec["losses"] and np.array_equal(altered["head"], matrices["head"])
            stops["stop-"+stop] = Metric(projection(altered, GROUPS))
    full_spectrum = np.linalg.eigvalsh(np.stack(list(matrices.values())))
    assert (full_spectrum[:, -1] > 0).all()
    spectral_ratio = float(min(0, np.min(full_spectrum[:, 0] / full_spectrum[:, -1])))
    assert spectral_ratio >= -1e-10
    for q in QUERIES:
        query = tag+"-"+q
        row = tables["requests"][query]
        assert row["name"] == query
        full, ties = metric.ranking(q)
        head, head_ties = Metric(matrices["head"]).ranking(q)
        agree(full, row["full_order"], query+"/full")
        agree(head, row["head_order"], query+"/head")
        assert ties == row["full_ties"] and head_ties == row["head_ties"]
        agree(spectral_ratio, row["psd_ratio"], query+"/spectrum")
        agree(audit, row["audit"], query+"/audit")
        agree(controls(meta[name]["rows"], q, head, full, metric), row["controls"], query+"/controls")
        for label, groups in PROXIES.items():
            proxy = Metric(projection(matrices, groups))
            ranking, _ = proxy.ranking(q)
            obs = metric.targets(ranking, full)
            visible = proxy.dot(proxy.center, ranking, ranking)
            gates, sample_pairs = decisions(ranking, full, obs, draws[query], visible > 0)
            output = dict(targets=obs, proxy_order=ranking, visible_sq=visible,
                          proxy_cos=proxy.cosine(proxy.center, ranking, full), decision=gates)
            agree(output, tables["attention"]["requests"][query][label], query+"/"+label)
            if label == "head":
                for k, v in (("targets", obs), ("visible_sq", visible), ("decision", gates)):
                    agree(v, row[k], query+"/primary/"+k)
            if ((label == "head" and query == "easy2-letter-single") or
                (label == "attention45" and query == "openbook7-text-average")):
                print("boundary", query, label, "discordances", obs["m"], "pilot", sample_pairs,
                      "overlap", obs["overlap"], "centered", format(obs["cos"], ".9f"),
                      "raw", format(obs["raw"], ".9f"), "proxy-only", sorted(set(ranking[:16])-set(full[:16])),
                      "full-only", sorted(set(full[:16])-set(ranking[:16])))
            for method, gate in gates.items():
                for split in ("all", "held" if int(name[-1]) >= 2 else "development"):
                    n = counts[split, q, label, method]
                    n["attempts"] += 1
                    n["good"] += gate["good"]
                    n["pass"] += gate["approved"]
                    n["wrong"] += gate["wrong"]
                    n["full"] += gate["full"]
        cells = {}
        for label, groups in mechanisms():
            active = Metric(projection(matrices, groups))
            cells[label] = mechanism_fields(active, metric, head, full, q)
        for label, active in stops.items():
            cells[label] = mechanism_fields(active, metric, head, full, q)
        agree(cells, tables["interventions"]["rows"][query], query+"/interventions")
        agree(shapley(cells, before, after), row["shapley"], query+"/shapley")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."),
                        help="repository root containing the pinned artifacts/tc-followup tree")
    parser.add_argument("--all", action="store_true", help="full guarded worker replay")
    args = parser.parse_args()
    bundle = args.root / "artifacts/tc-followup"
    selection = bundle / "selection"
    manifest = selection / "primary.sha256"
    assert sha256(manifest.read_bytes()).hexdigest() == MANIFEST
    pins = dict()
    for line in manifest.read_text().splitlines():
        digest, path = line.split("  ")
        assert path not in pins and sha256((args.root/path).read_bytes()).hexdigest() == digest, path
        pins[path] = digest
    print("pinned", MANIFEST, len(pins), "verified files")
    receipt_codes = {x: pins["artifacts/tc-followup/selection/"+x]
                     for x in ("features.py", "prepare.py", "collect.py")}
    meta, draws = read(selection/"prepared.json"), read(bundle/"plans/draws.json")
    design(meta, draws, read(bundle/"plans/public.json"), read(selection/"public-files.json"))
    results = selection / "results"
    tables = {k: read(results/(k+suffix)) for k, suffix in
              (("requests", ".json"), ("attention", ".json.gz"), ("interventions", ".json.gz"))}
    assert tuple(tables["attention"]["groups"]) == GROUPS and tuple(tables["interventions"]["fields"]) == FIELDS
    tags = [f"{kind}{j}-{loss}" for j in range(8) for kind in KINDS for loss in LOSSES]
    names = {tag+"-"+q for tag in tags for q in QUERIES}
    assert (set(tables["requests"]) == set(tables["attention"]["requests"])
            == set(tables["interventions"]["rows"]) == names)
    assert set(tables["attention"]["energy"]) == set(tags)
    chosen = tags if args.all else SAMPLE
    counts, maxima = defaultdict(Counter), Counter()
    before, after = block_orders()
    for tag in chosen:
        poll()
        inspect(tag, selection/"grams", tables, draws, meta, receipt_codes, maxima, before, after, counts)
    print("recomputed", len(chosen), "panel/loss tables,", 2*len(chosen), "requests,",
          10*len(chosen), "proxy/request comparisons")
    print("direct subset largest scaled error", " ".join(f"{k}={v:.3g}" for k,v in sorted(maxima.items())))
    for split, label in (("all", "head"), ("held", "attention45")):
        for q in QUERIES:
            for method in ("kendall", "recall", "exact", "direction", "thinned"):
                n = counts[split, q, label, method]
                print(split, q, label, method, "attempts/good/pass/wrong/full-candidates",
                      *(n[k] for k in ("attempts", "good", "pass", "wrong", "full")))
    for label in PROXIES:
        print("held single", label, "Kendall/recall/exact/direction good",
              *(counts["held", "single", label, method]["good"] for method in
                ("kendall", "recall", "exact", "direction")))
    print("PASS", "complete" if args.all else "sample", "kernel, order, control, gate and mechanism replay")


if __name__ == "__main__":
    assert __debug__
    main()
