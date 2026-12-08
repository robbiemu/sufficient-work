#!/usr/bin/env python3
"""Replay exact candidate retrieval under uniform additive live-max slack."""
import argparse
import importlib.util
import json
import math
from pathlib import Path

import numpy as np

PILOTS = Path("artifacts/kv-cache-reuse/rolling-pilots")
BUCKETS = PILOTS / "native-buckets"
IDENTITY = ("model", "workload", "nominal", "layer", "group", "position")
GRID_POINTS = (0., .25, .5, 1., 1.5, 2., 3., 4., 5.)
RESOLUTION = 1/1024


def load_file(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


wire = load_file("native_buckets", BUCKETS / "replay.py")
ref, prior = wire.ref, wire.prior


def data(capture):
    assert prior.digest(capture) == prior.TEST_SHA
    rows_path = prior.INDEX / "rows/smollm3/pg19-65536/layer_17.json.gz"
    rows = prior.read_json_gz(rows_path)["rows"]
    with np.load(capture, allow_pickle=False) as file:
        positions = file["query_positions"]
        q = prior.decode(file["q"][[0, -1], :4])
        k = file["k"][:, 0].copy()
        v = file["v"][:, 0].copy()
    assert len(positions) == 384 and positions[[0, -1]].tolist() == [r["position"] for r in rows]
    assert all(r["input_sha256"] == prior.TEST_SHA for r in rows)
    return positions, q, k, v, rows


def prepared(capture):
    positions, q, k, v, rows = data(capture)
    native_path = BUCKETS / "receipt.json"
    comparison = json.loads(native_path.read_bytes())["queries"]
    split_path = PILOTS / "split-prefix/actual_22.json"
    split = {a["offset"]: a for a in json.loads(split_path.read_bytes())}
    directed_path = PILOTS / "directed-sampled-output/receipt.json"
    directed = json.loads(directed_path.read_bytes())["queries"]
    pools = ((positions + 1 - 64) // wire.PAGE) * wire.PAGE
    stages = np.unique(pools)
    assert stages.tolist() == list(range(rows[0]["m"], rows[-1]["m"] + 1, wire.PAGE))
    writer = wire.Writer()
    seals = []
    for step, pool in enumerate(stages.tolist()):
        seal = writer.advance(k, v, pool)
        seal["offset"] = int(np.flatnonzero(pools == pool)[0])
        seals.append(seal)
        if step in (0, len(stages) - 1):
            i = int(step > 0)
            row = rows[i]
            yield writer, q[i], k[:row["n"]], v[:row["n"]], row, comparison[i], split[row["offset"]], directed[i], seals[:]


class ExactReplay:
    def __init__(self, writer, q, k, v, row, native, split, directed):
        self.writer, self.q, self.k, self.v = writer, q, k, v
        self.row, self.native, self.split, self.directed = row, native, split, directed
        self.m, self.n = row["m"], row["n"]
        self.seed = ref.seed_for(tuple(row[f] for f in IDENTITY), 0)
        self.expected = native["arms"]["live_bounds_grant"]["transcript"]
        self.comparators = dict(signed=native["signed_selective"]["total_K_B"], split=split["paid_K_B"])
        assert split["transcript"] == self.expected == directed["transcript"]
        assert split["signed_K_B"] == self.comparators["signed"]
        self.layout = ref.signed_model(k[:self.m])
        # Grant generation and post-run verifier only. A paid route receives
        # just these cap tables, its chronological seed, and its paid operands.
        full_keys = prior.decode(k)
        self.dense = q @ full_keys.T / math.sqrt(wire.D)
        self.winners = np.argmax(self.dense, axis=1)
        self.weight = np.exp(self.dense - self.dense.max(axis=1, keepdims=True))
        self.caps = wire.live_caps(writer, prior.scores(q, full_keys[:self.m])[1])
        self.checked = {}

    def evaluate(self, delta):
        if delta in self.checked:
            return self.checked[delta]
        start = wire.RawKeys(self.q, self.k, self.m)
        caps = self.caps if delta == 0. else tuple(prior.up(c + delta) for c in self.caps)
        bounds = wire.Bounds(self.writer, self.q, caps)
        shift, lower, pivot = wire.funded_pivot(start, bounds)
        pivot_rows, pivot_blocks = int(start.paid[:self.m].sum()), len(bounds.fine)
        data = wire.sample_adaptively(start, bounds, self.v, self.m, shift, lower, self.seed, self.writer.vmax)
        levels, entries, heavy, out, path, marks, vals, work = data
        pool = start.paid[:self.m]
        summary = (self.m // wire.PAGE + 2 * len(bounds.fine)) * wire.LINE
        ties = start.tie_rows * wire.ROW
        raw = (int(pool.sum()) + self.n - self.m) * wire.ROW + ties
        signed = ref.key_bill(pool, self.n - self.m, self.layout)["signed_lines_B"] + ties
        # Audit starts after the route terminates and fixes all costs.
        if not hasattr(self, "tape"):
            self.tape = ref.ClockForest(ref.dyadic_roots(self.m), self.seed).complete(self.m)
            assert prior.sha(self.tape.astype("<f8").tobytes()) == self.row["replicas"][0]["shared_mark_sha256"]
            self.truth_entries = np.searchsorted(-wire.GRID, -(self.weight[:, :self.m] / self.tape))
        assert pivot == self.winners.tolist()
        assert np.array_equal(shift, self.dense.max(axis=1))
        assert prior.transcript(entries, heavy) == self.expected
        assert levels.tolist() == self.directed["stops"]
        reached = marks > 0
        assert np.array_equal(marks[reached], self.tape[reached])
        for head, level, hits, hot in path:
            expected = self.truth_entries[head] <= level
            assert np.array_equal(hits, np.flatnonzero(expected))
            assert np.array_equal(hot, np.flatnonzero(expected & (self.weight[head, :self.m] >= wire.GRID[level])))
        fp32 = out.astype("<f4")
        assert prior.sha(fp32.tobytes()) == self.directed["output_sha256"]
        result = dict(delta_logits=delta, upper_weight_multiplier=math.exp(delta),
                      distinct_proposals=int(reached.sum()), pivot_rows=pivot_rows,
                      pivot_block_records=2 * pivot_blocks, distinct_pool_keys=int(pool.sum()),
                      sample_value_rows=len(vals), checks=len(path), stops=levels.tolist(),
                      summary_B=summary, seal_records=self.m // wire.PAGE,
                      bucket_records=2 * len(bounds.fine),
                      raw_backing_and_suffix_B=raw, signed_backing_and_suffix_B=signed, tie_reread_B=ties,
                      raw_K_B=summary + raw, signed_reveal_K_B=summary + signed,
                      raw_total_summary_allowance_B={c: b - raw for c, b in self.comparators.items()},
                      signed_total_summary_allowance_B={c: b - signed for c, b in self.comparators.items()},
                      raw_net_bound_allowance_B={c: b - raw - summary for c, b in self.comparators.items()},
                      signed_net_bound_allowance_B={c: b - signed - summary for c, b in self.comparators.items()},
                      common_V_and_suffix_B=(len(vals) + self.n - self.m) * wire.ROW,
                      common_norm_B=wire.LINE,
                      unopened_ordinary_mass_fraction=(self.weight[:, :self.m][:, ~pool].sum(axis=1) /
                                                        self.weight.sum(axis=1)).tolist(),
                      max_missed_HT_mass=0., max_missed_sampled_count=0,
                      paid_key_mask_sha256=prior.sha(pool.tobytes()), checked_transcript=self.expected,
                      checked_fp32_sha256=self.directed["output_sha256"], work=work)
        if delta == 0.:
            grant = self.native["arms"]["live_bounds_grant"]
            assert result["distinct_proposals"] == grant["distinct_sample_proposals"]
            assert result["raw_K_B"] == grant["raw_query_K_B"]
            assert result["signed_reveal_K_B"] == grant["signed_random_query_ledger_K_B"]
            assert np.array_equal(pool, np.unpackbits(np.frombuffer(prior.base64.b64decode(grant["key_address_mask"]),
                                          dtype="u1"), bitorder="little").astype(bool))
        self.checked[delta] = result
        print(f"{self.row['offset']} {delta:.9f} proposal={result['distinct_proposals']} "
              f"raw={result['raw_K_B']} signed_addresses={result['signed_reveal_K_B']}", flush=True)
        return result

    def bracket(self, field, limit):
        low = max((x for x, r in self.checked.items() if r[field] < limit), default=None)
        high = min((x for x, r in self.checked.items() if r[field] >= limit), default=None)
        assert low is not None
        while high is None:
            self.evaluate(max(self.checked) + 1.)
            high = min((x for x, r in self.checked.items() if r[field] >= limit), default=None)
        assert low < high
        while high - low > RESOLUTION:
            middle = (low + high) / 2
            if self.evaluate(middle)[field] < limit:
                low = middle
            else:
                high = middle
        return dict(last_passing_grid_logit=low, first_losing_grid_logit=high,
                    passing_K_B=self.checked[low][field], losing_K_B=self.checked[high][field])

    def run(self, bracket=True):
        for width in GRID_POINTS:
            self.evaluate(width)
        crossings = {}
        if bracket:
            for field in ("raw_K_B", "signed_reveal_K_B"):
                crossings[field] = {name: self.bracket(field, value) for name, value in self.comparators.items()}
        checks = [self.checked[x] for x in sorted(self.checked)]
        for a, b in zip(checks, checks[1:]):
            for field in ("raw_K_B", "signed_reveal_K_B", "distinct_proposals", "bucket_records"):
                assert a[field] <= b[field], (self.row["offset"], field)
        return dict(offset=self.row["offset"], n=self.n, pool=self.m, comparators_K_B=self.comparators,
                    bracket_resolution=RESOLUTION, crossings=crossings, runs=checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--grid-only", action="store_true")
    args = parser.parse_args()
    results = []
    for writer, q, k, v, row, native, split, directed, seals in prepared(args.capture):
        results.append(ExactReplay(writer, q, k, v, row, native, split, directed).run(not args.grid_only))
        prior.save_json(args.output, dict(revision="2e303809e9fbe9b1aa55c6bdba654558aacabc8d",
                                        source_sha256=prior.digest(Path(__file__)), raw_sha256=prior.TEST_SHA,
                                        seals=seals, exact_slack=results))


if __name__ == "__main__":
    main()

