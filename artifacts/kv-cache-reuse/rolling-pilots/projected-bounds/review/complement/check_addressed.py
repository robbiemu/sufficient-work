"""Exhaustive small rank cases and instrumented paid-row query replay."""
import argparse
from fractions import Fraction
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path
import sys

import numpy as np


TEST_SHA = "539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495"
COMPARATORS = {0: (3609984, 148224), 383: (3418240, 97536)}


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def rank_cases(mapping):
    subsets = valid_ranks = 0
    for length in range(15):
        universe = set(range(length))
        for high_count in range(length + 1):
            for subset in itertools.combinations(range(length), high_count):
                expected = sorted(universe - set(subset))
                ranks = np.arange(len(expected), dtype=np.int64)
                actual, visits = mapping(np.array(subset, dtype="<u2"), ranks)
                assert actual.tolist() == expected
                assert visits <= len(subset).bit_length() * len(ranks)
                subsets += 1
                valid_ranks += len(ranks)
    high = np.r_[np.arange(0, 32768), np.arange(32769, 65535)].astype("<u2")
    ranks = np.array([1, 0, 1, 0], dtype=np.int64)
    actual, visits = mapping(high, ranks)
    assert actual.tolist() == [65535, 32768, 65535, 32768]
    assert visits <= 4 * len(high).bit_length()
    return {"subsets": subsets, "valid_small_ranks": valid_ranks, "uint16_edge": actual.tolist()}


class Source:
    """Allow subviews and address gathers. Charge rows at content access."""
    def __init__(self, words, log, name, start=0, stop=None):
        self.words = words
        self.log, self.name = log, name
        self.start = start
        self.stop = len(words) if stop is None else stop

    def __getitem__(self, wanted):
        if isinstance(wanted, slice):
            start, stop, step = wanted.indices(self.stop - self.start)
            assert step == 1
            return Source(self.words, self.log, self.name, self.start + start, self.start + stop)
        local = np.asarray(wanted)
        assert local.ndim == 1 and local.dtype.kind in "iu"
        assert np.all((local >= 0) & (local < self.stop - self.start))
        absolute = local + self.start
        self.log[self.name].append(absolute)
        return self.words[absolute]

    def astype(self, dtype):
        addresses = np.arange(self.start, self.stop, dtype=np.int64)
        self.log[self.name].append(addresses)
        return self.words[self.start:self.stop].astype(dtype)


def fixture_truth(model, k, n, m, oracle):
    support = oracle.ds
    q_unit, k_unit = support.min_bf_scale(model), support.min_bf_scale(k)
    q, key = support.bf(model), support.bf(k)
    qi = (q * q_unit).astype(np.int64)
    ki = (key * k_unit).astype(np.int64)
    assert np.array_equal(qi / q_unit, q) and np.array_equal(ki / k_unit, key)
    assert 2 * q.shape[1] * int(abs(qi).max()) * int(abs(ki).max()) < 2**63
    dots = qi @ ki.T
    witnessed = dots[:, np.r_[0, np.arange(m, n)]].max(1)
    assert np.array_equal(dots.max(1), witnessed)
    exponent = 1 - (q_unit * k_unit).bit_length()
    wlo, whi = oracle.exp_interval(dots - witnessed[:, None], exponent)
    return q, dots.argmax(1), wlo, whi


def replay_case(producer, issuer, exact_check, q, k, v, m, n, seed, vmax, pivot, wlo, whi, previous, expected):
    offset, power = previous["offset"], previous["power"]
    cap = 2.0 ** (-power)
    high_mask = (wlo[:, :m] >= cap).any(0)
    assert np.array_equal(high_mask, (whi[:, :m] >= cap).any(0))
    high = np.flatnonzero(high_mask).astype("<u2")
    rest = np.flatnonzero(~high_mask)
    generator = np.random.Generator(np.random.Philox([0xBE4A9137, offset, power, 2048]))
    ranks = generator.integers(len(rest), size=2048)
    addresses = rest[ranks]
    clocks = generator.integers(0, 2**32, size=2048, dtype=np.uint64).astype(float) * 2.**-32
    hits = clocks * cap <= wlo[:, addresses]
    assert np.array_equal(hits, clocks * cap <= whi[:, addresses])
    reference_addresses, comparisons = producer.complement_addresses(high, ranks)
    assert np.array_equal(reference_addresses, addresses)
    assert comparisons == expected["complement_rank_comparisons"]
    dedup = np.unique(addresses)
    assert len(dedup) == expected["audit_rows"]
    retained = np.union1d(high, dedup)
    omitted = rest[~np.isin(rest, dedup)]
    assert hits.sum(1).tolist() == expected["counts"]
    for h, (hit_count, upper, reported) in enumerate(zip(expected["counts"], previous["limit"],
                                                         expected["omitted_ordinary_mass_cap"], strict=True)):
        exact_check.dyadic_limit(2048, hit_count, upper)
        before = Fraction(upper) * len(rest) * Fraction(cap)
        assert Fraction(reported) >= max(0, before - exact_check.exact_sum(wlo[h, dedup]))
        assert Fraction(reported) >= exact_check.exact_sum(whi[h, omitted])
    assert pivot.tolist() == expected["pivot"]

    ledger = {"K": [], "V": []}
    native_fallback = producer.approx.full_completion
    fallback_cut = {}
    def counted_fallback(*args):
        fallback_cut.update({name: len(batch) for name, batch in ledger.items()})
        return native_fallback(*args)
    producer.approx.full_completion = counted_fallback
    try:
        receipt = producer.serve(q, Source(k, ledger, "K"), Source(v, ledger, "V"),
                                 m, n, seed, vmax, high, power, offset, issuer)
    finally:
        producer.approx.full_completion = native_fallback
    assert all(expected[name] == value for name, value in receipt.items())

    prefix = {name: log[:fallback_cut.get(name, len(log))] for name, log in ledger.items()}
    tail = np.arange(m, n, dtype=np.int64)
    assert len(prefix["K"]) == 2
    assert np.array_equal(prefix["K"][0], np.r_[high, tail])
    assert np.array_equal(prefix["K"][1], dedup)
    assert np.array_equal(prefix["V"][0], tail)
    assert np.isin(np.concatenate(prefix["V"][1:]), retained).all()
    assert all(len(np.unique(np.concatenate(log))) == sum(map(len, log)) for log in prefix.values())
    assert all(len(batch) < m for items in prefix.values() for batch in items)
    line, row_B = 128, 256
    list_B = ((2 * len(high) + line - 1) // line + 1) * line
    k_pre_B, v_pre_B = (row_B * sum(map(len, prefix[name])) for name in ("K", "V"))
    assert k_pre_B + list_B == receipt["ledger_K_B"]
    assert list_B == receipt["high_list_B"]
    assert m * row_B == expected["high_manufacture_K_B"]
    counts = dict(offset=offset, power=power, m=m, n=n, high_sha256=hashlib.sha256(high.tobytes()).hexdigest(),
                  rank_draws_sha256=hashlib.sha256(addresses.astype("<u4").tobytes()).hexdigest(),
                  complement_comparisons=comparisons, list_B=list_B, K_before_fallback_B=k_pre_B,
                  V_before_fallback_B=v_pre_B, norm_B=line, high_rows=len(high), audit_rows=len(dedup),
                  tail_rows=len(tail), fallback=bool(fallback_cut))
    if fallback_cut:
        assert all(len(batches) == fallback_cut[name] + 1 and np.array_equal(batches[-1], np.arange(n))
                   for name, batches in ledger.items())
        actual_unique = receipt["fallback"]
        assert actual_unique["total_K_B"] == row_B * n + list_B
        assert actual_unique["total_V_B"] == row_B * n and actual_unique["norm_B"] == line
        counts.update(reused_K_B=actual_unique["total_K_B"], reused_V_B=actual_unique["total_V_B"],
                      full_redecode_K_B=k_pre_B + actual_unique["total_K_B"],
                      full_redecode_V_B=v_pre_B + actual_unique["total_V_B"])
    else:
        assert v_pre_B == receipt["ledger_V_B"]
        cmp_k, cmp_v = COMPARATORS[offset]
        counts["remaining_K_plus_V_B"] = cmp_k + cmp_v - (k_pre_B + list_B + v_pre_B)
        counts["levels"] = [x["level"] for x in receipt["issued"]]
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "archive", "producer", "packet", "oracle", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    assert __debug__
    root = args.repo / "artifacts/kv-cache-reuse/rolling-pilots"
    sys.path[:0] = [str(path) for path in (args.packet, args.oracle,
                                          root / "progressive-prefix", args.repo / "scripts")]
    import progressive_rows as p
    import kv_cert_intervals as iv
    from audit_mass import cp_hi

    producer = load("producer", args.producer / "addressed_audit.py")
    exact_check = load("exact_check", args.oracle / "check.py")
    gate = load("gate", root / "directed-sampled-output/gate.py")
    issuer = load("issuer", root / "directed-sampled-output/replay.py")
    approx = load("approx", root / "bound-slack/approximate/approximate_slack.py")
    producer.p, producer.iv, producer.gate, producer.approx, producer.cp_hi = p, iv, gate, approx, cp_hi
    approx.p, approx.iv, approx.gate, approx.PROB = p, iv, gate, Fraction(3, 400)
    gate.logs = approx.budgets
    issuer.p, issuer.iv = p, iv
    issuer.glo, issuer.ghi = gate.exact_grid(p.GRID)
    expected = json.loads((args.producer / "addressed-audit.json").read_bytes())["results"]
    with args.archive.open("rb") as file:
        sha = hashlib.file_digest(file, "sha256").hexdigest()
    assert sha == TEST_SHA
    cases = rank_cases(producer.complement_addresses)
    replay = []
    with np.load(args.archive, allow_pickle=False) as raw:
        q_words = raw["q"][[0, 383], :4]
        positions = raw["query_positions"][[0, 383]]
        k_all, v_all = raw["k"][:, 0], raw["v"][:, 0]
    for off, position, q_native in zip((0, 383), positions, q_words, strict=True):
        n = int(position) + 1
        m = (n - 64) // 128 * 128
        k, v = k_all[:n], v_all[:n]
        q, pivot, wlo, whi = fixture_truth(q_native, k, n, m, exact_check)
        decoded = exact_check.ds.bf(v[:m])
        vmax = float(iv.norm_bounds(decoded)[1].max())
        v_unit = exact_check.ds.min_bf_scale(v[:m])
        vi = (decoded * v_unit).astype(np.int64)
        assert np.array_equal(vi / v_unit, decoded)
        max_squared = 0
        for start in range(0, m, 1024):
            slab = vi[start : start + 1024].astype(object)
            max_squared = max(max_squared, (slab * slab).sum(1).max())
        assert Fraction(vmax) ** 2 >= Fraction(max_squared, v_unit ** 2)
        seed = p.ref.seed_for(("smollm3", "pg19", 65536, 17, 0, n - 1), 0)
        originals = json.loads((args.packet / f"audit-{off}.json").read_bytes())
        policy_receipts = (case for case in expected if case["offset"] == off)
        for previous, recorded in zip(originals, policy_receipts, strict=True):
            result = replay_case(producer, issuer, exact_check, q, k, v, m, n, seed, vmax, pivot,
                                 wlo, whi, previous, recorded)
            replay.append(result)
            print(off, result["power"], result["fallback"], result["K_before_fallback_B"],
                  result["V_before_fallback_B"], flush=True)
    with args.output.open("x") as f:
        json.dump(dict(archive_sha256=sha, small=cases, paid=replay), f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
