"""Tiny ordinary-mass checks, including the zero-width cut and exact tick limits."""
from fractions import Fraction as F
import json

import numpy as np

from check_reader import data, store, PHASE, bf16
from issue import Run
from ordinary import H, MAX_POOL, TICKS, certify, ranked, ticks


def zero_geometry():
    q, k, v = data(128)
    result = []
    for n in (1, 64, 191, 192):
        run = Run(store(k[:n], v[:n]), q, PHASE, 17)
        note = certify(run)
        if n < 192:
            assert not run.log["issued"] and run.width == run.m == 0
            assert note["reason"] == "primary dense" and note["unopened"] == note["whole_skips"] == 0
            assert note["extra_K_B"] == 0 and note["traffic"]["K_terms_B"]["raw_keys"] == 256*n
        result.append([n, run.width, run.log["dense_reason"], note["reason"], note["extra_K_B"]])
    return result


def boundaries():
    prices = np.array([1., 3., 1.e-299, 2.**750])
    weights = np.broadcast_to(
        np.array([0., 2.**-1074, 1/3, 1., 2.**40-1, 2.**40, 2.**900, np.inf]),
        (4, 8))
    units = ticks(weights, prices)
    assert ((0 <= units) & (units <= TICKS+1)).all()
    for h in range(H):
        for j in range(8):
            if units[h, j] <= TICKS:
                assert F(float(prices[h])) * F(float(weights[h, j])) <= int(units[h, j])
    assert units[0, 0] == 1 and units[0, 3] == 2
    assert units[0, 4] == TICKS and units[0, 5] == TICKS+1
    assert (units[:, -1] == TICKS+1).all()
    assert MAX_POOL*(TICKS+1) < 2**61
    cost = np.array([[2, 0, TICKS+1, 0], [0, 2, 0, 1],
                     [2, 0, 0, 0], [0, 2, 0, 1]], dtype="i8")
    assert ranked(cost, np.array([2, 3, 2, 3])).tolist() == [True, True, False, True]
    assert ranked(cost, np.array([2, 2, 2, 2])).tolist() == [True, False, False, True]
    assert not ranked(cost, np.zeros(4, dtype="i8")).any()
    assert not len(ranked(cost[:, :0], np.zeros(4, dtype="i8")))
    return units.tolist()


def force_refine():
    # Same true logit on the pool, a strong sink and exact V = e0.
    # Prefix visits must not modify any of the issued words or tape counters.
    n = 4096+64
    k, v = np.zeros((2, n, 128))
    v[:, 0] = 1.
    k[0, 0] = 1.
    q = np.zeros((4, 128))
    q[:, 0] = 112.
    run = Run(store(bf16(k), bf16(v)), q, PHASE, 19)
    assert run.log["issued"] and not run.log["k3"]["passed"]
    saved = json.dumps(run.log, sort_keys=True)
    output = run.output.copy()
    note = certify(run)
    assert json.dumps(run.log, sort_keys=True) == saved and np.array_equal(run.output, output)
    assert note["reason"] == "refined" and 0 < note["unopened"] < run.m-1
    assert note["extra_K_rows"] > 0 and note["extra_K_B"] >= 256 * note["extra_K_rows"]
    realized = note["unopened"] / (np.exp(112./np.sqrt(128.)) + n-1)
    assert all(realized <= u <= .025 for u in note["upper"])
    return {k: note[k] for k in ("unopened", "extra_K_rows", "extra_K_B", "ticks", "upper")}


if __name__ == "__main__":
    print(json.dumps(dict(zero=zero_geometry(), ticks=boundaries(), refinement=force_refine()),
                     sort_keys=True, indent=2))
