"""Replay the frozen first-query pilot and the paired key-line ablation."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb, fsum, isclose, isfinite, sqrt
from pathlib import Path
import sys


ARCHIVE = Path(__file__).resolve().parents[2] / "tc-followup"
SELECTION = ARCHIVE / "selection"
PLANS = ARCHIVE / "plans"
MODELS = {"70": 6, "160": 12}
FRESH = {"bool": "BoolQ", "math": "GSM8K", "extract": "SQuAD", "same": "MRPC"}
TRANSFER = [f"{task}{j}" for task in ("common", "quartz", "wiki", "program") for j in (1, 2, 3)]
VARIANTS = {"head": "readout", "control": "plus control", "all": "plus key lines",
            "omit": "full minus key lines"}
IDS = range(64)
ROWS = 68
QUERY = 64
PILOT_SIZE = 32
CUTOFFS = (48, 51)


def load(path, expected_digest=None):
    data = path.read_bytes()
    if expected_digest is not None:
        assert sha256(data).hexdigest() == expected_digest, path
    return json.loads(decompress(data) if path.suffix == ".gz" else data)


def full_reference(path, tag, task, digest):
    ref = load(path, digest)
    assert (ref["model"], ref["key"], ref["ids"]) == (tag, task, list(range(ROWS)))
    groups = ["head", "embedding", "final"] + [
        f"{group}{i}" for i in range(MODELS[tag]) for group in ("attn", "mlp")
    ]
    assert ref["groups"] == groups
    assert len(ref["grams"]) == len(groups)
    return ref


def gram_sum(parts):
    terms = [fsum(entries) for entries in zip(*parts, strict=True)]
    assert len(terms) == ROWS * (ROWS + 1) // 2
    return terms


def gram_entry(gram, i, j):
    if i > j:
        i, j = j, i
    # The upper triangle is packed row by row, including the diagonal.
    return gram[i * (2 * ROWS - i - 1) // 2 + j]


def scores(gram):
    query_norm2 = gram_entry(gram, QUERY, QUERY)
    assert query_norm2 > 0
    result = []
    for i in IDS:
        candidate_norm2 = gram_entry(gram, i, i)
        assert candidate_norm2 > 0
        result.append(gram_entry(gram, i, QUERY) / sqrt(candidate_norm2 * query_norm2))
    assert all(map(isfinite, result))
    ordered = sorted(result)
    assert min(b - a for a, b in zip(ordered, ordered[1:])) > 1e-12
    return result


def rank(values, ids=IDS):
    return sorted(ids, key=lambda i: (-values[i], i))


def inversion_edges(full, proxy):
    position = {v: i for i, v in enumerate(proxy)}
    return [(u, v) for u, v in combinations(full, 2) if position[u] > position[v]]


def inversion_count(edges, ids):
    ids = set(ids)
    return sum(u in ids and v in ids for u, v in edges)


def scan_orders(full, proxy):
    """Use both rankings to keep the set of live vertices small."""
    full_pos = {v: i for i, v in enumerate(full)}
    proxy_pos = {v: i for i, v in enumerate(proxy)}
    front = sorted(full, key=lambda v: (min(full_pos[v], proxy_pos[v]), full_pos[v]))
    back = sorted(full, key=lambda v: (max(full_pos[v], proxy_pos[v]), full_pos[v]), reverse=True)
    return front, back


def update_cosine(full_gram, first, second, centered):
    def weights(winners):
        ids = set(winners[:16])
        return [4 * (i in ids) - int(centered) for i in IDS]

    def dot(a, b):
        return fsum(a[i] * b[j] * gram_entry(full_gram, i, j) for i in IDS for j in IDS)

    x, y = weights(first), weights(second)
    xx, yy = dot(x, x), dot(y, y)
    assert xx > 0 and yy > 0
    return dot(x, y) / sqrt(xx * yy)


def check_target(gram, full, proxy, m, *observations):
    hits = len(set(full[:16]) & set(proxy[:16]))
    raw = update_cosine(gram, full, proxy, centered=False)
    centered = update_cosine(gram, full, proxy, centered=True)
    for observed in observations:
        assert (m, hits, hits == 16) == (observed["m"], observed["overlap"], observed["perfect"])
        for result, field in [(raw, "raw"), (centered, "cos"), (1 - m / 1008, "tau")]:
            assert isclose(result, observed[field], abs_tol=2e-12, rel_tol=2e-12), (result, field)
    return hits, raw, centered


def distribution(n, edges, order, size):
    """Count each induced edge total for all subsets of the requested size."""
    neighbors = [0] * n
    for u, v in edges:
        neighbors[u] |= 1 << v
        neighbors[v] |= 1 << u

    remaining = (1 << n) - 1
    live_masks = []
    for v in order:
        remaining ^= 1 << v
        live_masks.append(sum(1 << u for u in range(n)
                              if not (remaining & (1 << u)) and neighbors[u] & remaining))

    # Pack the size-by-edge polynomial in an integer. Each coefficient is at
    # most 2**n, so a cell with more than n bits cannot carry into its neighbor.
    cell_bytes = n // 8 + 1
    cell_bits = 8 * cell_bytes
    stride = len(edges) + 1
    bit_limit = (size + 1) * stride * cell_bits
    limit = (1 << bit_limit) - 1
    max_states = 1 << max(mask.bit_count() for mask in live_masks)
    digits = (bit_limit + sys.int_info.bits_per_digit - 1) // sys.int_info.bits_per_digit
    assert 2 * max_states * (digits * sys.int_info.sizeof_digit + 512) < 1_500_000_000

    # Keys are selected past vertices still touching some future vertex.
    # Including v charges its edges to those selected neighbors exactly once.
    states = {0: 1}
    for v, live in zip(order, live_masks, strict=True):
        after = {}
        for chosen, polynomial in states.items():
            skip = chosen & live
            after[skip] = after.get(skip, 0) + polynomial
            added_edges = (chosen & neighbors[v]).bit_count()
            include = (chosen | (1 << v)) & live
            shifted = (polynomial << (cell_bits * (stride + added_edges))) & limit
            if shifted:
                after[include] = after.get(include, 0) + shifted
        states = after
    assert set(states) == {0}
    packed = states[0].to_bytes(bit_limit // 8, "little")
    start = size * stride * cell_bytes
    return tuple(int.from_bytes(packed[i:i + cell_bytes], "little")
                 for i in range(start, len(packed), cell_bytes))


def check_moments(n, edges, size, counts):
    degrees = Counter(v for edge in edges for v in edge)
    adjacent = sum(comb(d, 2) for d in degrees.values())
    disjoint = comb(len(edges), 2) - adjacent

    def extensions(vertices):
        return comb(n - vertices, size - vertices) if size >= vertices else 0

    assert sum(counts) == comb(n, size)
    assert sum(k * total for k, total in enumerate(counts)) == len(edges) * extensions(2)
    assert sum(k * (k - 1) * total for k, total in enumerate(counts)) == 2 * (
        adjacent * extensions(3) + disjoint * extensions(4)
    )


def check_small_graphs():
    n = 5
    row_ids = range(n)
    for proxy in permutations(row_ids):
        edges = inversion_edges(row_ids, proxy)
        for size in range(n + 1):
            brute = Counter(inversion_count(edges, ids) for ids in combinations(row_ids, size))
            counts = tuple(brute[k] for k in range(len(edges) + 1))
            assert counts == distribution(n, edges, row_ids, size)
            assert counts == distribution(n, edges, proxy[::-1], size)
            check_moments(n, edges, size, counts)
    print("Brute force, total and two factorial moments agree for 120 five-row orders and every size.")


def check_receipts(tag, task, summary, names, depth, sample, discord, values):
    approved = discord <= CUTOFFS[0]
    for rotation in ("first", "second"):
        for method in ("full", "policy"):
            file = f"{tag}-{task}-{rotation}-{method}.json.gz"
            rec = load(SELECTION / "fresh" / file, summary["inputs"][file])
            proposed = method == "policy"
            release = proposed and approved
            assert (rec["model"], rec["key"], rec["action"], rec["label"]) == (tag, task, rotation, method)
            assert rec["selected"] == (names if proposed else [])
            assert rec["depth"] == (depth if proposed else MODELS[tag])
            assert rec["pilot"] == release
            assert rec["discord"] == (discord if proposed else None)
            assert rec["sample"] == (sample if proposed else [])
            for kind, ids in (("full", sample if release else IDS),
                              ("proxy", IDS if release else sample if proposed else [])):
                saved = {int(i): value for i, value in rec[kind].items()}
                assert set(saved) == set(ids)
                assert rank(saved, ids) == rank(values[kind], ids)
                assert all(isclose(saved[i], values[kind][i], abs_tol=2e-12, rel_tol=2e-12) for i in ids)
            assert rec["order"] == rank(values["proxy" if release else "full"])


def replay_fresh(draws):
    total = comb(64, PILOT_SIZE)
    approved_draws, observed_releases = Counter(), Counter()
    print(f"Uniform subsets per request {total}")
    print("Model Task Depth Inversions Pilot Hits Raw Centered Pass48 Pass51 Prob48 Prob51")
    for tag, layers in MODELS.items():
        summary = load(SELECTION / "results" / f"fresh-{tag}.json")
        for task, label in FRESH.items():
            name = f"{tag}-{task}-reference-reference.json.gz"
            ref = full_reference(SELECTION / "fresh" / name, tag, task, summary["inputs"][name])
            parts = ref["grams"]
            energy = [gram_entry(g, QUERY, QUERY) for g in parts]
            total_energy = fsum(energy)
            assert min(energy) >= 0 and total_energy > 0
            choices = [[0]] + [[0, 2, *range(len(parts) - 2 * d, len(parts))]
                               for d in range(1, layers)]
            depth, mask = next(
                (d, mask) for d, mask in enumerate(choices)
                if fsum(energy[i] for i in mask) / total_energy >= .9
            )
            full_gram = gram_sum(parts)
            values = {"full": scores(full_gram), "proxy": scores(gram_sum(parts[i] for i in mask))}
            full, proxy = rank(values["full"]), rank(values["proxy"])
            edges = inversion_edges(full, proxy)
            draw = draws[task]["single"]
            assert sorted(draw) == list(IDS)
            sample = draw[:PILOT_SIZE]
            discord = inversion_count(edges, sample)
            observations = []
            for saved in (ref["requests"]["single"], summary["rows"]["single"][task]):
                assert saved["info"]["selected_depth"] == depth
                chosen = saved["methods"]["chosen"]
                assert chosen["pre"] is None
                assert isclose(chosen["share"], fsum(energy[i] for i in mask) / total_energy)
                assert (full[:16], proxy[:16]) == (chosen["reference"], chosen["selected"])
                assert discord == chosen["inversions"]
                assert (discord <= CUTOFFS[0]) == chosen["pilot"]
                observations.append(chosen["target"])
            check_receipts(tag, task, summary, [ref["groups"][i] for i in mask], depth, sample, discord, values)
            hits, raw, centered = check_target(full_gram, full, proxy, len(edges), *observations)
            front, back = scan_orders(full, proxy)
            counts = distribution(64, edges, front, PILOT_SIZE)
            assert counts == distribution(64, edges, back, PILOT_SIZE)
            check_moments(64, edges, PILOT_SIZE, counts)
            passes = [sum(counts[:cut + 1]) for cut in CUTOFFS]
            for cut, count in zip(CUTOFFS, passes, strict=True):
                approved_draws[cut] += count
                observed_releases[cut] += discord <= cut
            print(tag, label, depth, len(edges), discord, hits, f"{raw:.6f}", f"{centered:.6f}", *passes,
                  *(f"{float(Fraction(count, total)):.16f}" for count in passes))
    print("All eight distributions agree across both scans and satisfy both factorial moments.")
    requests = len(MODELS) * len(FRESH)
    for cut in CUTOFFS:
        expected = Fraction(approved_draws[cut], total)
        work = requests * 64 - PILOT_SIZE * expected
        observed = observed_releases[cut]
        print(f"Cutoff {cut}  fixed-draw releases {observed}  full candidates {requests * 64 - PILOT_SIZE * observed}")
        print(f"Cutoff {cut}  expected releases {float(expected):.12f}  full candidates {float(work):.12f}")
        print(f"Cutoff {cut}  expected releases fraction {expected}  full candidates fraction {work}")


def replay_ablation(fresh_draws, transfer_draws):
    report = load(SELECTION / "results" / "depth-report.json.gz")
    counts = {name: Counter() for name in VARIANTS}
    misses = []
    for tag in MODELS:
        for bank, tasks in (("fresh", FRESH), ("transfer", TRANSFER)):
            rows = report[tag][bank]["rows"]
            assert set(rows) == set(tasks)
            for task in tasks:
                row = rows[task]
                stem = f"{tag}-{task}"
                name = f"{stem}-reference-reference.json.gz" if bank == "fresh" else f"{stem}.json.gz"
                ref = full_reference(SELECTION / bank / name, tag, task, row["reference"])
                lines = load(SELECTION / "depth" / f"{stem}.json.gz", row["source"])
                assert (lines["tag"], lines["task"], lines["fresh"]) == (tag, task, bank == "fresh")
                assert lines["reference"] == row["reference"] and lines["names"] == ["key", "control", "query"]
                draw = fresh_draws[task]["single"] if bank == "fresh" else transfer_draws[f"{task}-single"]["kendall"]
                assert sorted(draw) == list(IDS)
                sample = draw[:PILOT_SIZE]
                head = ref["grams"][0]
                full_gram = gram_sum(ref["grams"])
                assert len(lines["grams"]) == MODELS[tag]
                keys, controls, _ = zip(*lines["grams"], strict=True)
                key_gram = gram_sum(keys)
                proxies = {"head": head, "control": gram_sum([head, *controls]),
                           "all": gram_sum([head, *keys]),
                           "omit": [f - k for f, k in zip(full_gram, key_gram, strict=True)]}
                full = rank(scores(full_gram))
                for variant, gram in proxies.items():
                    proxy = rank(scores(gram))
                    edges = inversion_edges(full, proxy)
                    discord = inversion_count(edges, sample)
                    stored = row["queries"]["single"]["test"][variant]
                    assert (proxy[:16], full[:16]) == (stored["first"], stored["reference"])
                    assert (discord, discord <= 48) == (stored["sub"], stored["approved"])
                    hits, raw, centered = check_target(full_gram, full, proxy, len(edges), stored)
                    counts[variant].update(panels=1, kendall=len(edges) <= 504, hits=hits >= 12,
                                           centered=centered >= .8, exact=hits == 16, released=discord <= 48)
                    if variant == "all" and discord <= 48 and centered < .8:
                        misses.append((stem, discord, len(edges), hits, raw, centered))
    print("Stored first-query ablation  Panels Kendall Hits12 Centered Exact Released")
    for name, label in VARIANTS.items():
        print(label, *(counts[name][key] for key in ("panels", "kendall", "hits", "centered", "exact", "released")))
    for stem, discord, m, hits, raw, centered in misses:
        print(f"Released direction miss  {stem}  sample {discord}  population {m}  hits {hits} "
              f" raw {raw:.6f}  centered {centered:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    fresh = load(PLANS / "fresh-draws.json")
    transfer = load(PLANS / "transfer-draws.json")
    check_small_graphs()
    replay_fresh(fresh)
    replay_ablation(fresh, transfer)
