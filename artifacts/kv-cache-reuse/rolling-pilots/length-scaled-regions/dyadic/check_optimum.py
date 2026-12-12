"""Independent interval witness for the two K3 oracle optima.

This post-issuance calculation is allowed to use the complete score array.
Its achievable prices apply only to a selector given the full oracle.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from audit_paid import population
from calibrate import BANK, OFFSETS
from dyadic_index import Writer
from inputs import decode, digest, history
from issue import Run, rounded_up
from lifecycle import grow
from replay_paid import phase_for, seed_for


def integer_weights(lo, hi):
    assert (0 <= lo).all() and (lo <= hi).all() and np.isfinite(hi).all()
    # Common scale per head would change the multipliers. Use one for all.
    _, e = np.frexp(lo)
    scale = 1 << max(0, 53-int(e.min()))
    def unit(x):
        p, q = float(x).as_integer_ratio()
        assert scale % q == 0
        return p*(scale//q)
    return scale, [[unit(x) for x in a] for a in lo], [[unit(x) for x in a] for a in hi]


def check(writer, q, k, v, pos, offset, mpfr):
    n = int(pos[offset])+1
    grow(writer, k, v, n)
    run = Run(writer, decode(q[offset]), phase_for(n-1, writer.targets), seed_for(n))
    assert run.log["issued"]
    old = run.log["traffic"]
    ref = Path(__file__).with_name("evidence")/f"pg19-65536-{offset}.json"
    assert old == json.loads(ref.read_bytes())["reader"]["traffic"]
    _, origin, lo, hi, _ = population(run.q, writer.k[:n], writer.v[:n], writer.m, mpfr)
    assert np.array_equal(origin, run.origins)
    unit, lower, upper = integer_weights(lo, hi)
    bought = set(map(int, run.access.key_rows))
    remain = sorted(set(range(n)) - bought)
    dual = (16, 1, 0, 0) if offset == 127 else (1, 0, 0, 0)
    primal = (4, 1, 0, 0) if offset == 127 else (1, 0, 0, 0)

    # Necessary even with free side information. A selector that passes
    # must retain >=39/40 of any nonnegative combination of true weights.
    def floor(mult):
        total = 39*sum(m*sum(row) for m, row in zip(mult, lower))
        def weight(i):
            return 40*sum(m*row[i] for m, row in zip(mult, upper))
        value = sum(weight(i) for i in bought)
        j, gap = 0, None
        if value < total:
            for term in sorted(map(weight, remain), reverse=True):
                gap = total-value
                value += term
                j += 1
                if value >= total:
                    break
        assert value >= total
        return j, gap

    counts = [floor([int(j == h) for j in range(4)])[0] for h in range(4)]
    need, shortfall = floor(dual)
    assert need > 0 and shortfall > 0 and need >= max(counts)
    first, second = [set(map(int, layer.ids)) for layer in run.access.prefix_buffers]
    eligible = [i for i in remain if i//4 in first and i//4 in second]
    def rank(i):
        return -sum(m*row[i] for m, row in zip(primal, upper)), i
    ids = np.array(sorted(sorted(eligible, key=rank)[:need]), dtype="<i8")
    assert len(ids) == need
    selected = bought | set(map(int, ids))
    passes = []
    for low, high in zip(lower, upper):
        kept = sum(low[i] for i in selected)
        missing = sum(high)-sum(high[i] for i in selected)
        assert 39*missing <= kept
        passes.append(rounded_up(F(missing, missing+kept)))
    # Explicitly request both prefix strings, even for a neighbor on an
    # already staged line. No new line from either stream is necessary.
    run.access.codes(0, ids)
    run.access.codes(1, ids)
    run.access.keys(ids)
    delta = run.access.receipt()["K_B"] - old["K_B"]
    assert delta == 256*need
    return dict(offset=offset, prior_K_B=old["K_B"], candidate_rows=len(eligible),
                dual=dual, ranking=primal, separate_head_floors=counts,
                scale_power=unit.bit_length()-1, shortfall_units=shortfall,
                extra_rows=need, extra_B=delta, upper=passes,
                rows_sha256=digest(ids.astype("<u8")))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("mpfr", type=Path)
    args = p.parse_args()
    q, k, v, pos = history(args.raw, "pg19-65536")
    writer = Writer(len(k), BANK.read_bytes(), tuple(int(pos[t]) for t in OFFSETS))
    grow(writer, k, v, int(pos[0])+1)
    print(json.dumps([check(writer, q, k, v, pos, j, args.mpfr) for j in (127, 255)],
                     indent=2, sort_keys=True))
