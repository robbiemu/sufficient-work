"""Replay exact ranked batches using a certified prefix of the last full rank."""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import heapq
import json
from math import inf, lcm, nextafter
from pathlib import Path
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[3]
MIXED = REPO / "artifacts/rekv-solve/mixed-selection"
sys.path[:0] = [str(REPO / "scripts"), str(MIXED)]

from kv_refinekv_rescore import MA, MT, RA, RB, Group, Header
from replay import Index, Input, synthetic
from threshold_floor import ints

MANIFEST = "9a19b473459e51d2e44a5476bf21ff7375a3c276f83d9f378b0c29a008c811c6"
PAIR_BYTES = 16
RANK_RECORD_BYTES = 12
ROUNDS = 32


def upper_float(numerator, denominator):
    value = Fraction(numerator, denominator)
    rounded = float(value)
    if Fraction.from_float(rounded) < value:
        rounded = nextafter(rounded, inf)
    return Fraction.from_float(rounded)


def full_rank(table, z, t, live):
    """Each current shared score is an integer over the same positive divisor."""
    scale = lcm(*z, *t)
    weights = [(scale // tv, scale // zv) for zv, tv in zip(z, t)]

    def score(page):
        return max(
            mass * a + distortion * b
            for ((mass, distortion), (a, b)) in zip(
                (line[page] for line in table.pairs), weights
            )
        )

    order = sorted(((score(page), page) for page in live), key=lambda x: (-x[0], x[1]))
    return scale, score, order


class CachedRank:
    def __init__(self):
        self.records = []
        self.head_totals = []
        self.front = 0
        self.reads = 0
        self.writes = 0
        self.pairs = 0
        self.refreshes = 0
        self.certified = 0
        self.visits = 0

    def reset(self, ranked, scale, totals, heads):
        self.head_totals = list(totals)
        self.records = [(pid, upper_float(risk, scale)) for risk, pid in ranked]
        self.front = 0
        self.writes += len(ranked)
        self.pairs += heads * len(ranked)
        self.refreshes += 1

    def select(self, live, totals, heads, size, scale, score, max_visits):
        """Return the ordered top batch, or request a full rank."""
        multiplier = max(Fraction(old, new) for old, new in zip(self.head_totals, totals))
        pool = []
        visits = 0
        for index in range(self.front, len(self.records)):
            page, old_upper = self.records[index]
            self.reads += 1
            if page not in live:
                if index == self.front:
                    self.front += 1
                continue
            if len(pool) == size and Fraction(pool[0][0], scale) > multiplier * old_upper:
                self.certified += 1
                self.visits += visits
                return [-pid for (_, pid) in sorted(pool, reverse=True)]
            if visits == max_visits:
                break
            candidate = score(page), -page
            self.pairs += heads
            visits += 1
            if len(pool) < size:
                heapq.heappush(pool, candidate)
            elif candidate > pool[0]:
                heapq.heapreplace(pool, candidate)
        else:
            assert len(pool) == size
            self.certified += 1
            self.visits += visits
            return [-pid for (_, pid) in sorted(pool, reverse=True)]
        self.visits += visits
        return None

    def receipt(self):
        return {
            "checked_coefficient_pairs": self.pairs,
            "rank_record_reads": self.reads,
            "rank_record_writes": self.writes,
            "full_rankings": self.refreshes,
            "prefix_certificates": self.certified,
            "speculative_pages_checked": self.visits,
            "logical_selection_bytes": (
                PAIR_BYTES * self.pairs + RANK_RECORD_BYTES * (self.reads + self.writes)
            ),
        }


def replay(table):
    heads, pages = len(table.pairs), len(table.pairs[0])
    live = set(range(pages))
    z = [suffix + sum(row) for suffix, row in zip(table.suffix, table.m)]
    t = [suffix + sum(row) for suffix, row in zip(table.suffix, table.cap)]
    paths = {name: CachedRank() for name in ("batch_only", "quarter_scan")}
    box = Index(table.pairs, 16, "box")
    scan_pairs = 0
    rounds = 0
    prefixes = {}
    for step in range(ROUNDS):
        size = ((step + 1) * pages + ROUNDS - 1) // ROUNDS - (step * pages + ROUNDS - 1) // ROUNDS
        if size == 0:
            continue
        scale, score, order = full_rank(table, z, t, live)
        expected = [page for (_, page) in order[:size]]
        mass_weights = [scale // tv for tv in t]
        distortion_weights = [scale // zv for zv in z]

        def head_score(h, mass, distortion):
            return mass * mass_weights[h] + distortion * distortion_weights[h]

        assert box.query(head_score, take=size) == expected
        box.open(expected)
        scan_pairs += heads * len(live)
        rounds += 1
        for mode, path in paths.items():
            cap = size if mode == "batch_only" else max(size, len(live) // 4)
            result = None if not path.records else path.select(live, t + z, heads, size, scale, score, cap)
            if result is None:
                path.reset(order, scale, t + z, heads)
                result = expected
            assert result == expected, (step, mode, result, expected)
        for page in expected:
            for h in range(heads):
                assert table.m[h][page] > 0 and table.opened[h][page] > 0 and table.cap[h][page] > 0
                z[h] += table.opened[h][page] - table.m[h][page]
                t[h] += table.opened[h][page] - table.cap[h][page]
        live.difference_update(expected)
        if rounds in (8, 16):
            prefixes[str(rounds)] = {
                "scan_bytes": PAIR_BYTES * scan_pairs,
                "box16_bytes": box.report()["charged_bytes"],
                **{mode: path.receipt()["logical_selection_bytes"] for mode, path in paths.items()},
            }
    assert not live and t == z
    return {
        "pages": pages,
        "rounds": rounds,
        "prefix_selection_bytes": prefixes,
        "scan_pairs": scan_pairs,
        "scan_logical_selection_bytes": PAIR_BYTES * scan_pairs,
        "box16_logical_selection_bytes": box.report()["charged_bytes"],
        **{mode: path.receipt() for mode, path in paths.items()},
    }


def bf16(bits):
    return (bits.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def nominal_input(group):
    # Reconstruct exact integers for the represented nominal score planes.
    # Directed Eq. 4 acceptance uses separate planes and is outside this replay.
    table = Input([], [], [], [], [], [])
    for h, exponent in enumerate(group.exponent):
        arrays = (
            group.coeff[RA, h], group.coeff[RB, h], group.coeff[MA, h],
            group.coeff[MT, h], group.raw.mass[0, h], group.suffix.mass[0, h],
        )
        planes, unit = ints(arrays)
        # Wide planes share a binary exponent beyond the range of binary64.
        bottom = min(0, int(np.min(exponent)))
        a, b, m, t, opened, suffix = (
            [v << int(e - bottom) for v, e in zip(plane, exponent)]
            if wide else [v << -bottom for v in plane]
            for plane, wide in zip(planes, (True, False, False, True, False, False))
        )
        assert all(x >= 0 and y >= 0 for x, y in zip(a, b))
        table.pairs.append(list(zip(a, b)))
        table.m.append(m)
        table.cap.append(t)
        table.opened.append(opened)
        table.suffix.append(sum(suffix))
        table.units.append(unit << int(-bottom))
    return table


def decoder_panel(path, pin):
    manifest = path / "manifest.json"
    assert file_hash(manifest) == pin
    for case in json.loads(manifest.read_text())["prompts"]:
        prefix = case["prefill_length"]
        for layer in (0, 27):
            name = f"layer_{layer:02}.npz"
            capture = path / case["id"] / name
            assert file_hash(capture) == case["layer_file_sha256"][name]
            with np.load(capture, allow_pickle=False) as data:
                assert data["query_positions"].tolist() == case["query_positions"]
                for group in (0, 1):
                    k, v = bf16(data["k"][: prefix + 1, group]), bf16(data["v"][: prefix + 1, group])
                    q = bf16(data["q"][0, 6 * group : 6 * (group + 1)])
                    inp = Group(Header.build(k, v, prefix), q, k, v, prefix)
                    yield {
                        "prompt": case["id"],
                        "workload": case["workload"],
                        "layer": layer,
                        "kv_group": group,
                        "offset": 0,
                        **replay(nominal_input(inp)),
                    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--captures", type=Path)
    parser.add_argument("--manifest", default=MANIFEST, help="SHA-256 of capture manifest")
    args = parser.parse_args()
    result = {"synthetic": replay(synthetic())}
    if args.captures:
        result["capture_manifest_sha256"] = args.manifest
        result["rows"] = list(decoder_panel(args.captures, args.manifest))
        result["totals"] = {
            cohort: {
                "batch_only": dict(sum_receipts(rows, "batch_only")),
                "quarter_scan": dict(sum_receipts(rows, "quarter_scan")),
                "scan_bytes": sum(r["scan_logical_selection_bytes"] for r in rows),
                "box16_bytes": sum(r["box16_logical_selection_bytes"] for r in rows),
                "checkpoints": sum(r["rounds"] for r in rows),
            }
            for cohort in ("all", "pg19", "ruler")
            for rows in ([r for r in result["rows"] if cohort == "all" or r["workload"] == cohort],)
        }
    print(json.dumps(result, indent=2))


def sum_receipts(rows, policy):
    out = Counter()
    for row in rows:
        out.update(row[policy])
    return out


if __name__ == "__main__":
    main()
