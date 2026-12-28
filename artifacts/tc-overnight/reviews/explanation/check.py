"""From the project root, independently audit the saved rankings and token classes."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import comb, isclose
from pathlib import Path
from statistics import mean

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

ROOT = Path("artifacts/tc-overnight")
T = ROOT / "t"
N = 64
K = 16
CUT = 12
SIDES = ("head", "full")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def quota_check(classes, h, f, target):
    # Fill each class's full-order slots twice, putting head winners last or first.
    winners = set(h[:K])
    slots = [classes[i] for i in f]
    members = {c: [i for i in h if classes[i] == c] for c in set(classes)}
    for field, reverse in (("lower", True), ("upper", False)):
        pools = {c: iter(group[::-1] if reverse else group) for c, group in members.items()}
        filled = [next(pools[c]) for c in slots]
        endpoint = len(winners.intersection(filled[:K]))
        assert target[field] == endpoint
    # Average over the candidates eligible for each slot, then each ordered slot pair.
    probability = {c: Fraction(len(winners.intersection(group)), len(group))
                   for c, group in members.items()}
    assert Fraction(target["mean_hits"]) == sum(probability[c] for c in slots[:K])
    rank = {v: j for j, v in enumerate(h)}
    loss = Fraction(0)
    for (a, b), n in Counter(combinations(slots, 2)).items():
        outcomes = [rank[i] > rank[j] for i in members[a] for j in members[b] if i != j]
        loss += n * Fraction(sum(outcomes), len(outcomes))
    assert loss == Fraction(target["mean_inversions"])
    assert 1 - 2 * loss / comb(N, 2) == Fraction(target["mean_tau"])


def check_lengths(x, panel):
    # Reconstruct the budget from totals. Sort offers by round, then marker position.
    info = panel["inputs"]
    assert info["original_tokens"] == 65 * 17 + sum(map(sum, x["lengths"]))
    total = 0
    for lengths, keep, trunc in zip(x["lengths"], x["keep"], x["truncated"], strict=True):
        assert len(lengths) == len(keep) == 5
        assert all(type(n) is int and n >= 0 for n in lengths)
        offers = [(u // 2 if j == 0 else u, j)
                  for j, n in enumerate(lengths) for u in range(min(n, 47))]
        want = Counter(j for _, j in sorted(offers)[:47])
        assert [want[j] for j in range(5)] == keep
        assert trunc is (sum(lengths) > 47)
        total += 17 + sum(keep)
    assert total == info["input_tokens"] and sum(x["truncated"]) == info["truncated"]
    for v in (x["raw"], x["pieces"], x["ids"]):
        assert len(v) == 65 and all(v.index(i) == i for i in v)
    for i, j in combinations(range(65), 2):
        if x["raw"][i] == x["raw"][j]:
            assert x["pieces"][i] == x["pieces"][j]
        if x["pieces"][i] == x["pieces"][j]:
            assert x["lengths"][i] == x["lengths"][j] and x["ids"][i] == x["ids"][j]
        if x["ids"][i] == x["ids"][j]:
            assert sum(x["keep"][i]) == sum(x["keep"][j])


def restricted_tau(discordant, subset):
    return 1 - 2 * len(discordant & subset) / len(subset) if subset else None


def inspect(panel, x, report):
    check_lengths(x, panel)
    q, *y = panel["labels"]
    z = x["ids"][1:]
    assert len(y) == len(z) == N
    match = [a == q for a in y]
    counts = {k: len(set(x[k][1:])) for k in ("raw", "pieces", "ids")}
    counts.update(labeled=len(set(zip(y, z))), query=z.count(0),
                  query_labeled=sum(a == q and v == 0 for a, v in zip(y, z)),
                  truncated_candidates=sum(x["truncated"][1:]), truncated_query=int(x["truncated"][0]))
    assert counts == report["counts"] and sum(match) == report["match"]
    assert x["max_multiplicity"] == max(Counter(z).values())
    unique = len(set(x["ids"])) == 65
    pairs = set(combinations(range(N), 2))
    same = {(i, j) for i, j in pairs if y[i] == y[j]}
    both = {(i, j) for i, j in pairs if match[i] and match[j]}
    neither = {(i, j) for i, j in pairs if not (match[i] or match[j])}
    same_input = {(i, j) for i, j in pairs if z[i] == z[j]}
    ties = same_input & same
    ranks, orders = {}, {}
    for side in SIDES:
        rows = panel[side]["rows"]
        scores = [r[2] for r in rows]
        order = sorted(range(N), key=scores.__getitem__, reverse=True)
        assert order == panel[side]["order"]
        assert {(i, j) for i, j in pairs if scores[i] == scores[j]} == ties
        assert all(rows[i] == rows[j] for i, j in ties)
        assert report["changed_triples_same_labeled_input"][side] == 0
        assert scores[order[K - 1]] > scores[order[K]]
        assert sum(match[i] for i in order[:K]) == min(K, sum(match)) == report["selected_matching"][side]
        prefix = all(match[i] for i in order[:sum(match)])
        assert report["scores"][side] == dict(complete_label_prefix=prefix, comparison_tie=False,
                                            scores=len(set(scores)), triples=len(set(map(tuple, rows))))
        ranks[side] = {v: i for i, v in enumerate(order)}
        orders[side] = order
    h, f = (orders[s] for s in SIDES)
    quota_check(match, h, f, report["binary"])
    quota_check(y, h, f, report["four"])
    m = sum(match)
    lower = max(0, min(m, 2 * K - m))
    assert lower == report["binary"]["lower"]
    label = [i for flag in (True, False) for i in range(N) if match[i] == flag]
    for proposal, field in ((h, ""), (label, "label_")):
        assert len(set(proposal[:K]) & set(f[:K])) == report[field + "overlap"]
        inv = sum(ranks["full"][i] > ranks["full"][j] for i, j in combinations(proposal, 2))
        assert isclose(1 - 2 * inv / len(pairs), report[field + "tau"], abs_tol=1e-15)
    h_rank, f_rank = (ranks[s] for s in SIDES)
    bad = {(i, j) for i, j in pairs if (h_rank[i] - h_rank[j]) * (f_rank[i] - f_rank[j]) < 0}
    parts = dict(all=pairs, same_label=same, other_label=pairs - same, both_query=both,
                 neither_query=neither, only_one_query=pairs - both - neither)
    for name, part in parts.items():
        strict = part - ties
        distinct = part - same_input
        t = len(part & ties)
        assert report["pairs"][name] == dict(pairs=len(part), bad=len(bad & part), head_tie=t,
            full_tie=t, tied_both=t, strict=len(strict), strict_bad=len(strict & bad),
            distinct=len(distinct), distinct_bad=len(distinct & bad),
            same_input=len(part & same_input), same_input_label=t)
    name = panel["subject"]
    if name == "college_computer_science":
        assert (m, lower, report["overlap"], report["label_overlap"]) == (20, 12, 15, 12)
    if name == "moral_scenarios":
        assert len(set(x["raw"])) == len(set(x["pieces"])) == 65
        assert set(x["ids"]) == {0} and all(x["truncated"])
        assert sorted(Counter(y).values()) == [14, 15, 16, 19]
        assert len(ties) == 487 and len(both) == 120 and not both - ties
    if name == "college_chemistry":
        assert len(same_input) == 1 and not ties and m == 26
        assert all(all(match[i] for i in a[:26]) for a in (h, f))
        (i, j), = same_input
        assert [(h_rank[u] + 1, f_rank[u] + 1) for u in (i, j)] == [(53, 53), (12, 9)]
        assert len(bad) == 132 and report["overlap"] == 11
    return dict(name=name, unique=unique, lower=lower, head=report["overlap"] >= CUT,
                label=report["label_overlap"] >= CUT, ties=len(ties), n=len(both - ties),
                bad=len(bad & (both - ties)), tau=restricted_tau(bad, both - ties),
                all_bad=len(bad), all_strict=len(pairs - ties), cross_bad=len(bad - both - neither),
                cross=len(pairs - both - neither), raw=len(set(x["raw"])), pieces=len(set(x["pieces"])),
                truncated=sum(x["truncated"]))


def main():
    manifest = Path(__file__).with_name("inputs.sha256").read_text().splitlines()
    for entry in manifest:
        expected, path = entry.split("  ", 1)
        assert digest(Path(path)) == expected, path
    draws = read(ROOT / "plans/draws.json")
    receipt = read(T / "token-classes.json")
    report = read(ROOT / "reports/explanation.json")
    assert report["token_receipt"] == digest(T / "token-classes.json")
    assert receipt["source"] == digest(T / "night_duplicates.py")
    keys = [(s, i, name) for s in ("development", "audit", "final") for i, name in enumerate(draws[s])]
    assert len(keys) == len(set(k[2] for k in keys)) == 57
    final = []
    for key, x, result in zip(keys, receipt["rows"], report["rows"], strict=True):
        path = T / "panels" / f"{key[0]}-{key[1]:02}.json"
        panel = read(path)
        assert digest(path) == x["panel_sha256"]
        for item in (x, panel, result):
            assert (item["stage"], item["idx"], item["subject"]) == key
        for k, v in receipt["meta"].items():
            if k not in ("checks_s", "tokenizer_s"):
                assert panel["run"][k] == v
        row = inspect(panel, x, result)
        if key[0] == "final":
            final.append(row)
    print(f"{len(manifest)} input hashes, {len(keys)} panels, {65 * len(keys)} length allocations, "
          f"{2 * len(keys)} quota checks and {len(keys) * comb(N, 2)} pairs verified")
    summary = report["summary"]["final"]
    assert len(final) == summary["n"] == 26

    def total(field):
        return sum(r[field] for r in final)

    def passes(rows):
        return len(rows), sum(r["head"] for r in rows), sum(r["label"] for r in rows)

    forced = [r for r in final if r["lower"] >= CUT]
    free = [r for r in final if r["lower"] < CUT]
    unique = [r for r in final if r["unique"]]
    assert passes(forced) == (18, 18, 18) and passes(free) == (8, 7, 1)
    assert passes(unique) == (23, 23, 18)
    assert passes([r for r in free if r["unique"]]) == (6, 6, 1)
    assert len(forced) == summary["quota"]["binary"]["forced_threshold"]
    assert sum(r["lower"] == K for r in forced) == summary["quota"]["binary"]["forced_exact"] == 3
    assert summary["not_forced"] == dict(n=8, passes=7, label_passes=1)
    assert all(r["raw"] == r["pieces"] == 65 for r in final)
    assert [r["name"] for r in final if not r["unique"]] == ["college_chemistry", "formal_logic", "moral_scenarios"]
    assert total("truncated") == 1026 and summary["unique_prompts"] == len(unique)
    print("Final panels, head passes, label-only passes")
    print("  forced", *passes(forced), "  unforced", *passes(free), "  unique", *passes(unique))
    print("  unique and unforced", *passes([r for r in free if r["unique"]]))
    print("Final truncated inputs 1026/1690, panels with all 65 capped prompts distinct 23/26")
    assert total("ties") == 488 and total("all_bad") == 4677 and total("all_strict") == 51928
    assert total("cross_bad") == 2 and total("cross") == 19691
    assert total("bad") == 1037 and total("n") == 3359
    for part, bad, n in (("all", "all_bad", "all_strict"),
                         ("only_one_query", "cross_bad", "cross"), ("both_query", "bad", "n")):
        values = summary["pairs"][part]
        assert total(bad) == values["strict_bad"] and total(n) == values["strict"]
        assert values["pooled_strict"] == 1 - 2 * total(bad) / total(n)
    tau = 1 - 2 * total("bad") / total("n")
    defined = [r["tau"] for r in final if r["tau"] is not None]
    both = summary["pairs"]["both_query"]
    assert tau == both["pooled_strict"] and len(defined) == both["strict_per_task"]["defined"] == 25
    assert isclose(mean(defined), both["strict_per_task"]["mean"], abs_tol=1e-15)
    print("Final pairs tied by both 488/52416, of which moral_scenarios 487")
    print("All strict pairs 4677/51928 discordant, one query-label match 2/19691 discordant")
    print(f"Both matching, strict 1037/3359 discordant, pooled tau {tau:.9f}, "
          f"mean over 25 defined panels {mean(defined):.9f}")
    print("college_chemistry 26 matches first on each side, overlap 11, 132 inversions, no score ties")


if __name__ == "__main__":
    main()
