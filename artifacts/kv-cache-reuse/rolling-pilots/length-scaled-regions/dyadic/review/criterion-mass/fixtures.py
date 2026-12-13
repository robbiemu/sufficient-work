"""Adversarial K3 checks on small BF16 inputs, with observed backing gathers."""
from argparse import ArgumentParser
from collections import Counter
from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction
import json
import math
from pathlib import Path
import random
import sys
from unittest.mock import patch

import numpy as np


T = 1 << 40
SEED = 551
N = 1088


def inputs(mode):
    k = np.zeros((N, 128))
    v = np.zeros_like(k)
    v[:, 0] = 1.
    k[0, :3] = 1.
    m = N-64
    sign = np.where(np.arange(1, m)[:, None] % 2, 1, -1)
    k[1:m, :3] = sign * np.array([[.125, -.125, .25]])
    k[1:m, 3] = np.random.default_rng(SEED).integers(-4, 5, size=m-1)/16.
    q = np.zeros((4, 128))
    q[:, :4] = [[96, 0, 0, 4], [0, 96, 0, 4], [0, 0, 104, 8], [80, 16, 32, 0]]
    if mode == "one-flat":
        q[1] = 0.
    elif mode == "sink":
        q *= 2
    elif mode == "tilt":
        q *= 1.5
    elif mode == "initial":
        q[:, :4] = [[64, 0, 0, 4], [0, 60, 0, 4], [0, 0, 72, 8], [48, 8, 8, 0]]
    else:
        assert mode == "mixed"
    return q, k, v


def compare_mass(k, q, missing, caps):
    # A high-precision cross-check, independent of the reader's exponential.
    # Only four coordinates can contribute. Repeated patterns share weights.
    counts = Counter(map(tuple, k[:, :4]))
    absent = Counter(tuple(k[i, :4]) for i in missing)
    with localcontext() as ctx:
        ctx.prec = 60
        den = Decimal(128).sqrt()
        for h, cap in enumerate(caps):
            weights = {}
            for row in counts:
                dot = sum(Decimal(float(a))*Decimal(float(b)) for a, b in zip(row, q[h, :4]))
                weights[row] = (dot/den).exp()
            total = sum(weights[row]*n for row, n in counts.items())
            omit = sum((weights[row]*n for row, n in absent.items()), Decimal(0))
            assert omit/total <= Decimal.from_float(cap) <= Decimal("0.025")


def experiment(mode, fail=False):
    import issue
    import ordinary
    from bounds import LineBuffer
    from check_reader import store, bf16, PHASE

    q, k, v = inputs(mode)
    writer = store(bf16(k), bf16(v))
    assert not writer.disabled and (writer.width, writer.m) == (4, N-64)
    source = [writer.k, writer.v, *writer.stages]
    seen = [set() for _ in source]
    original = LineBuffer.take

    class Probe(np.ndarray):
        def __getitem__(self, ids):
            group, = [i for i, a in enumerate(source) if np.shares_memory(self, a)]
            assert isinstance(ids, np.ndarray) and ids.ndim == 1
            for i in map(int, ids):
                assert i not in seen[group]
                seen[group].add(i)
            return np.asarray(super().__getitem__(ids))

    def gather(buffer, src, idx):
        return original(buffer, src.view(Probe), idx)

    with patch.object(LineBuffer, "take", gather):
        run = issue.Run(writer, q, PHASE, SEED)
        assert run.log["issued"]
        frozen = deepcopy(run.log), run.output.tobytes(), set(seen[1])
        old = [set(group) for group in seen]
        original_lower = ordinary.raw_lower
        calls = 0

        def lower(r, ids):
            nonlocal calls
            calls += 1
            value = original_lower(r, ids)
            if fail and calls == 2:
                raise OverflowError("forced after second lower sum")
            return value

        with patch.object(ordinary, "raw_lower", lower):
            note = ordinary.certify(run)
        assert frozen == (run.log, run.output.tobytes(), seen[1])
        assert run.tape.receipt() == run.log["random"]
        assert all(before <= after for before, after in zip(old, seen))

    keys, values, first, second = seen
    m = writer.m
    assert values <= keys and 0 in keys and set(range(m, N)) <= keys and second <= first
    if fail:
        assert note["reason"] == "mass scan" and len(keys) == N
        assert note["why"] == "forced after second lower sum"
        if mode == "tilt":
            assert first-old[2] and second-old[3]
    else:
        assert note["reason"] == ("initial" if mode == "initial" else "refined")
        assert all(i//4 in second for i in keys if 0 < i < m)

    def bill(groups):
        index = 128 + 33024 + 2688 + 4*m + 128*((m//32+127)//128) + 16*m//writer.width
        return index + 256*len(groups[0]) + 128*(len(groups[2])+len(groups[3]))

    assert bill(seen) == note["traffic"]["K_B"] and bill(old) == run.log["traffic"]["K_B"]
    assert bill(seen)-bill(old) == note["extra_K_B"]
    assert note["traffic"]["V_B"] == 256*len(values)
    missing = set(range(N))-keys
    blocked = {i//writer.width for i in keys if i < m} | {4*j//writer.width for j in first | second}
    assert note["whole_skips"] == m//writer.width-len(blocked)
    assert len(missing) == note["unopened"]
    compare_mass(k, q, missing, note["upper"])
    if mode == "one-flat":
        assert 40*len(keys) >= 39*N and bill(seen) > 256*N
    if mode == "sink":
        assert note["whole_skips"] > 0 and bill(seen) < 256*N
    return dict(reason=note["reason"], whole_skips=note["whole_skips"], missing=len(missing),
                extra_lines=[len(first-old[2]), len(second-old[3])], before_B=bill(old),
                cumulative_B=bill(seen), dense_B=256*N)


def arithmetic():
    from ordinary import ranked, ticks

    rng = random.Random(221130)
    for _ in range(250):
        n = rng.randrange(0, 12)
        c = np.array([[rng.choice([0, 1, 3, 4, 5, T, T+1]) for _ in range(n)] for _ in range(4)], "i8")
        budget = [rng.choice([0, 1, 2, 3, 6, 8, 12, T-1]) for _ in range(4)]
        left, ids = budget.copy(), []
        for i in sorted(range(n), key=lambda i: (max(c[:, i]), i)):
            if any(w < q for w, q in zip(left, c[:, i])):
                break
            ids.append(i)
            left = [w-int(q) for w, q in zip(left, c[:, i])]
        assert np.flatnonzero(ranked(c, np.array(budget, "i8"))).tolist() == sorted(ids)
    for _ in range(100):
        def draw(emin):
            return math.ldexp(1+rng.random(), rng.randint(emin, 1022))
        p = np.array([draw(-1022) for _ in range(4)])
        caps = np.array([[draw(-1074) for _ in range(16)] for _ in range(4)])
        charged = ticks(caps, p)
        for (i, j), z in np.ndenumerate(charged):
            assert 1 <= z <= T+1
            if z <= T:
                assert Fraction(float(caps[i, j]))*Fraction(float(p[i])) <= int(z)
    return dict(prefix_cases=250, product_cases=6400)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("pack", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.pack.resolve()))
    runs = {mode: experiment(mode) for mode in ("one-flat", "initial", "mixed", "sink", "tilt")}
    for mode in ("mixed", "tilt"):
        runs[mode+"-failure"] = experiment(mode, True)
    print(json.dumps(dict(seed=SEED, rows=N, runs=runs, arithmetic=arithmetic()),
                     indent=2, sort_keys=True, allow_nan=False))
