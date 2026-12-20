"""Small control instances. Only the test generator knows the adversarial rows."""

import json
from decimal import Decimal, localcontext

import numpy as np

from greedy_ref import greedy
from select_mask import (
    BETA_DEN,
    Dense,
    Packed,
    coordinate,
    exact_row,
    load_greedy,
    rounded,
    scale,
    select,
)
from tables import check, examples, paley, walsh


def force(func, table, count=4):
    # m = d and a prefix of rows defeats each successive mask.
    d = len(table)
    x = np.zeros((d, d), np.float32)
    params = scale(d, d)
    s = np.ones(d, dtype=np.int8)
    for j in range(count):
        x[j] = table[0] * s
        r, _ = rounded(x[: j + 1], params.q)
        s = coordinate(func, table, r, params)
    return x


def run():
    if not __debug__:
        raise RuntimeError("enable assertions")
    func = load_greedy()
    rng = np.random.default_rng(20261220)
    parity = 0
    for d in [1, 2, 3, 5, 8, 16, 32, 64, 127, 128, 256, 512]:
        for m in [1, 3, 8, 512, 2049, 2624, 3776, 16384]:
            a = scale(m, d)
            with localcontext() as c:
                c.prec = 60
                lam = (2 * Decimal(4 * m * d).ln()).sqrt()
                assert a.q == int(32 * d * (1 + lam)) + 1
                assert a.limit == int(a.q * lam) and a.beta == int(BETA_DEN * lam)
        for m in (1, 3, 7):
            h = 1 - 2 * rng.integers(0, 2, (d, d), dtype=np.int8)
            a = scale(m, d)
            x = rng.normal(size=(m, d)).astype("f4")
            if m >= 3:
                x[0] = 0
                x[1] = np.ldexp(x[1], rng.integers(-145, 117, size=d))
                x[2, 0] = np.finfo("f4").max
            r, _ = rounded(x, a.q)
            assert np.array_equal(r, np.array([exact_row(row, a.q) for row in x]))
            expected = r.astype("i8") @ h.astype("i8").T
            for query in (Dense, Packed):
                assert np.array_equal(query(h, a.q)(r), expected)
            s = coordinate(func, h, r, a)
            assert int(abs((r * s).astype("i8") @ h.astype("i8").T).max()) + d <= a.limit
            if d <= 32:
                assert list(s) == greedy(h, r, a.q, a.beta, BETA_DEN)
                parity += 1
    # Exact ties and signed zeros, including smallest positive binary32.
    values = np.array([[3, 4, 0, 0], [0, 0, 0, 0], [1, -0.0, 0, 0]], np.float32)
    for x in (values, values.astype(np.uint32).view(np.float32)):
        r, n = rounded(x, 100)
        assert np.array_equal(r, [[60, 80, 0, 0], [0, 0, 0, 0], [100, 0, 0, 0]]) and n == 2
    subnormal = np.ones((1, 8), np.uint32).view(np.float32)
    assert [a["peak"] for a in select(walsh(8), subnormal, func)["attempts"]] == [2624, 1312]
    patterns = ["++++++++++++++++", "+++-+++-+++----+", "+++++-+-++---++-", "+++-+-++++-++---"]
    column_first = np.array(
        [[1 if ch == "+" else -1 for ch in row] for row in patterns], dtype=np.float32, order="F"
    )
    for method in ("dense", "packed", "greedy"):
        result = select(walsh(16), column_first, func, method)
        assert result["passed"] and (method == "greedy" or result["fallback"])
    h = paley()
    bad = h.copy()
    bad[2, 3] *= -1
    try:
        check(bad)
        raise AssertionError("invalid Hadamard accepted")
    except ValueError as exc:
        assert "not Hadamard" in str(exc)
    witness = force(func, h)
    test = select(h, witness, func)
    assert [t["kind"] for t in test["attempts"]] == ["plain", "repair", "repair", "repair", "fallback"]
    assert [t["active"] for t in test["attempts"][1:4]] == [[0], [0, 1], [0, 1, 2]]
    assert test["passed"] and test["fallback"]
    assert select(bad, witness, func)["passed"]
    # All plus meets the real bound on this row, yet fails the rounded check.
    x = np.array([[5] * 7 + [12]], np.float32)
    a = scale(1, 8)
    assert x.sum() ** 2 < float(2 * Decimal(32).ln()) * int((x * x).sum())
    boundary = select(walsh(8), x, func)
    assert a.q == 930 and [r["failures"] for r in boundary["attempts"]] == [1, 0]
    m = examples(np.ones(512, dtype=np.float32))
    ranks = {k: check(v)["rank"] for k, v in m.items()}
    assert ranks["walsh"] == 9 and min(ranks["paley"], ranks["mixed"]) > 9
    return dict(parity=parity, scales=96, products=36, ranks=ranks, boundary=boundary, forced=test)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
