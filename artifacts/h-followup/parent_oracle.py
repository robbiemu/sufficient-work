"""Post hoc stress test of the frozen Qwen4 W4A4 masks, using archived output SSE.

Each ratio is total frozen SSE / total hindsight SSE within one table and domain.
Parent picks the best of the 18 saved seven/eight-draw search winners for each
12-position parent. Common allows two picks per parent with a shared cut after
position 1..11. Free lets each parent choose its own cut. Token picks anew at
every position. B is the fewest parents needing a free cut for search to beat
frozen strictly (- if impossible). Severe counts frozen losses >10% against
Parent. These hypothetical choices see evaluation errors and have no timing
claim. See ../h1-qwen4/full_product_check.py for the original gates and costs.
"""

from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1] / "h1-qwen4"
MANIFEST = "974c2499c6edfc798ed9c51df6ed5221ff24fb23f422fa338cad4d58076be1b2"
DOMAINS = ("news", "docs", "c", "manual", "python", "headers")
SEEDS = (104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661, 308081)
PARENTS, WIDTH = 128, 12

# Severe counts and first strict crossover budgets in DOMAINS order, then
# exact maxima across domains for Parent, Common, Free and Token respectively.
EXPECTED = {
    "walsh": (
        [0, 0, 0, 1, 0, 0], [None, None, 101, None, 57, 59],
        [Fraction(15940323489267043775, 16087931960631956843),
         Fraction(15733253221499231581, 15757620888117238797),
         Fraction(15733253221499231581, 15632916117958985093),
         Fraction(15733253221499231581, 14930521664962651691)],
    ),
    "paley": (
        [0] * 6, [73, 32, None, 33, 102, 64],
        [Fraction(16211772834414773468, 16316799700779953821),
         Fraction(2005019223366132089, 2002642914425882287),
         Fraction(16040153786929056712, 15896470864535528043),
         Fraction(16040153786929056712, 15300812534554145075)],
    ),
    "mixed": (
        [29, 18, 23, 31, 21, 9], [0] * 6,
        [Fraction(17269662887313135987, 16005563911111875587),
         Fraction(17269662887313135987, 15909583158409400776),
         Fraction(5756554295771045329, 5262771601391997273),
         Fraction(16899291431322267213, 14916804413758074229)],
    ),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def scores(table, pins):
    for prefix in ("", "shift-"):
        name = f"evidence/{prefix}{table}-scores.jsonl.gz"
        data = (ROOT / name).read_bytes()
        require(sha256(data).hexdigest() == pins[name], name)
        for line in gzip.decompress(data).splitlines():
            row = json.loads(line)
            require(row["fit"] == pins[f"evidence/{table}-fit.json"], "fit pin")
            yield row


def compare(row):
    labels, sse = row["labels"], row["sse"]
    # Duplicate labels can share a winner. Plain and single have no separate entry.
    winners = {labels[f"{k}/{seed}"] for k in (7, 8) for seed in SEEDS}
    masks = [labels["seeded"], *sorted(winners)]
    require(all(len(sse[m]) == PARENTS * WIDTH for m in masks), "score count")
    # All stored binary64 scores are dyadic. Use the largest denominator as
    # an exact common scale, so all sums and gate decisions use integers.
    scale = max(v.as_integer_ratio()[1] for m in masks for v in sse[m])
    frozen, *search = [[int(v * scale) for v in sse[m]] for m in masks]
    total = sum(frozen)
    parent = severe = 0
    cuts = [0] * (WIDTH - 1)
    gains = []
    for i in range(0, len(frozen), WIDTH):
        prefixes = [list(accumulate(x[i : i + WIDTH], initial=0)) for x in search]
        best = min(x[-1] for x in prefixes)
        parent += best
        severe += 10 * sum(frozen[i : i + WIDTH]) > 11 * best
        split = [
            min(x[j] for x in prefixes) + min(x[-1] - x[j] for x in prefixes)
            for j in range(1, WIDTH)
        ]
        cuts = [a + b for a, b in zip(cuts, split, strict=True)]
        gains.append(best - min(split))

    # The same winner can serve both halves, so gains are nonnegative.
    # For a fixed budget, take the largest independent gains first.
    require(min(gains) >= 0, "negative split gain")
    saved = accumulate(sorted(gains, reverse=True), initial=0)
    budget = next((b for b, gain in enumerate(saved) if parent - gain < total), None)
    token = sum(map(min, zip(*search, strict=True)))
    costs = (parent, min(cuts), parent - sum(gains), token)
    require(parent >= costs[1] >= costs[2] >= token > 0, "oracle ordering")
    return severe, budget, [Fraction(total, cost) for cost in costs]


def main():
    manifest = (ROOT / "checksums.sha256").read_bytes()
    require(sha256(manifest).hexdigest() == MANIFEST, "Qwen4 manifest")
    pins = {path: digest for digest, path in map(str.split, manifest.decode().splitlines())}
    print("table  domain     Parent    Common      Free     Token   severe/128     B")
    for table, expected in EXPECTED.items():
        counts, budgets, ratios = [], [], []
        for domain, row in zip(DOMAINS, scores(table, pins), strict=True):
            require(row["domain"] == domain, "domain order")
            count, budget, values = compare(row)
            counts.append(count)
            budgets.append(budget)
            ratios.append(values)
            # The original 5% allowance applies separately to each domain.
            passes = 20 * count <= PARENTS
            require(passes == (table != "mixed"), f"{table}/{domain} severe gate")
            numbers = " ".join(f"{float(v):9.6f}" for v in values)
            status = "pass" if passes else "fail"
            shown = "-" if budget is None else str(budget)
            print(f"{table:6} {domain:7} {numbers}   {count:3} {status}    {shown:>3}")
        worst = list(map(max, zip(*ratios, strict=True)))
        require((counts, budgets, worst) == expected, f"{table} regression")


if __name__ == "__main__":
    main()
