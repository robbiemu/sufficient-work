"""Small exact fixed-header examples. Run with ordinary Python 3.11 and NumPy."""
from copy import deepcopy
from fractions import Fraction as F
from math import frexp
from pathlib import Path
from random import Random
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "calibration"))
import bracket_run as job
import exact_screen as screen
import interval as cert
import product_gram as product


def sample(first, second, exponent=0):
    """A pair of 72-by-32 targets with at most two nonzero output rows."""
    values = np.zeros((72, 64), dtype=object)
    values[:2, 0] = first
    values[:2, 32] = second
    scale = F(2) ** exponent
    gram = values.T @ values
    upper = gram[np.triu_indices(64)].tolist()
    totals = [sum(v*v for v in first), sum(v*v for v in second)]
    row2 = max(v*v for v in (*first, *second))
    col2 = max(totals)
    meta = dict(m=72, exponent=2*exponent, largest_row_sq=row2,
                largest_column_sq=col2, frobenius_sq=totals,
                small_gram=[float(v*scale**2) for v in upper])
    meta["tests"] = [
        screen.screen(72, b, r, row2*scale**2, col2*scale**2,
                      [t*scale**2 for t in totals])
        for r in (64, 256) for b in (4, 6, 8)
    ]
    exact = product.validate(values, exponent, meta)
    assert exact["numerators"] == upper and exact["powers"] == 2*exponent
    return values[:2] * scale, meta, exact


def total_squares(a):
    return sum(x*x for x in a.flat)


def compare_direct(target, case, trial, result):
    """Recompute both scalars and the dual cap in the two physical output rows."""
    (a, raw_q), (b, raw_x) = trial["Q"], trial["X"]
    q = np.array(raw_q, dtype=object).reshape(64, -1) * F(2)**(-a)
    x = np.array(raw_x, dtype=object).reshape(-1, 64) * F(2)**(-b)
    m = target @ q
    residual = target - m @ x
    s2 = F(case["sigma2"])
    shared = s2*(case["width"] + total_squares(m))
    blocks = (slice(0, 32), slice(32, 64))
    energies = [total_squares(target[:, cols]) for cols in blocks]
    losses = [shared + total_squares(residual[:, cols]) + total_squares(x[:, cols])
              for cols in blocks]
    assert F(result["upper"]) == max(v/w for v, w in zip(losses, energies, strict=True))
    if result["eta"] is None:
        return
    eta = F(result["eta"])
    t = F(trial["price"], cert.UNIT)
    w = np.repeat(np.array([t, 1-t], dtype=object), 32)
    y = residual / eta
    cap = np.eye(2, dtype=object)*s2 - (y*w) @ y.T
    assert min(cap.diagonal()) >= 0
    assert cap[0, 0]*cap[1, 1] >= cap[0, 1]**2
    inner = ((2*target*y - y*y)*w).sum()
    value = (case["width"]*s2 + inner)/(t*energies[0] + (1-t)*energies[1])
    assert F(result["lower"]) == value


def generated(target, case, meta, exact):
    estimate, trial = cert.estimate(meta, case)
    answer = cert.verify(exact, case, trial)
    assert cert.verify(exact, case, trial, answer["eta"]) == answer
    compare_direct(target, case, trial, answer)
    assert answer["tight"]
    return estimate, F(answer["lower"]), F(answer["upper"])


def norm_screen():
    # At m=72 the noise scale is the rational 4*d.
    _, meta, _ = sample((32, 0), (32, 0))
    case = meta["tests"][1]
    gamma2 = F(347, 1000)
    row_lower = (gamma2*72*32/(3*63**2))**2
    col_lower = gamma2*F(8, 3)*32**2/255**2
    assert case["gamma2"] == str(gamma2)
    word = case["word"]
    prev = screen.header(word-1)
    d = F(case["step"])
    assert (4*prev)**2 < max(row_lower, col_lower) <= (4*d)**2
    assert F(case["sigma2"]) == (4*d)**2
    screen.test()
    print("exact screen and predecessor", word, d, "sigma", 4*d)
    # One column concentrated on one row, or distributed over 64 rows.
    concentrated = np.zeros((72, 64), dtype=object)
    distributed = concentrated.copy()
    concentrated[0, (0, 32)] = 32
    distributed[:64, (0, 32)] = 4
    assert np.array_equal(concentrated.T @ concentrated, distributed.T @ distributed)
    totals = [1024, 1024]
    first = screen.screen(72, 4, 64, 1024, 1024, totals)
    second = screen.screen(72, 4, 64, 16, 1024, totals)
    assert F(first["step"]) > F(second["step"])
    print("same Gram and format, first passing steps", first["step"], second["step"])


def inadmissible_trial():
    target, meta, exact = sample((32, 0), (32, 0))
    case = meta["tests"][1]
    q = np.zeros((64, 2), dtype=object)
    q[0, 0] = 1
    x = np.zeros((2, 64), dtype=object)
    x[1, 32] = 4
    # Equal original batches must have equal images under a common linear map.
    # The second row of X differs between the identical columns.
    assert not np.array_equal(x[:, 0], x[:, 32])
    # The first coefficient of the physical weight is sqrt(6)*32.
    assert 6*32**2 > F(63, 2)**2
    sigma = 4*F(case["step"])
    optimum = (63*sigma**2 + 2*32*sigma)/32**2
    for coefficient in (4, 3):
        x[0, 0] = x[0, 32] = coefficient
        trial = dict(price=cert.UNIT//2, Q=[0, q.flatten().tolist()],
                     X=[2, x.flatten().tolist()])
        answer = cert.verify(exact, case, trial)
        compare_direct(target, case, trial, answer)
        assert optimum <= F(answer["upper"]) < F(1, 4)
        if coefficient == 4:
            assert F(answer["lower"]) <= optimum and answer["resolved"] == "yes"
            matched = trial
        else:
            assert answer["lower"] is None and answer["resolved"] == "unknown"
            assert (32*(1-F(coefficient, 4)))**2 > (2*sigma)**2
        print("inadmissible trial", F(coefficient, 4), "upper", answer["upper"],
              "verdict", answer["resolved"])

    coarser = meta["tests"][0]
    assert not coarser["guaranteed"] and F(coarser["step"]) == F(19, 64)
    x[0, 0] = x[0, 32] = 7
    x[1, 32] = 1
    trial = dict(price=cert.UNIT//2, Q=[3, q.flatten().tolist()], X=[0, x.flatten().tolist()])
    answer = cert.verify(exact, coarser, trial)
    compare_direct(target, coarser, trial, answer)
    assert F(answer["upper"]) < F(1, 4) and answer["lower"] is None
    assert answer["resolved"] == "unknown"
    print("four-bit upper with failed original quarter screen", answer["upper"],
          "verdict", answer["resolved"])

    # Standalone verification assumes the case's precomputed admission flag.
    d = screen.header(0)
    outside = dict(case, word=0, step=str(d), sigma2=str((4*d)**2),
                   guaranteed=False, constant_exceeds=False)
    answer = cert.verify(exact, outside, matched)
    center_cap = 64*F(63, 2)*F(255, 2)*d
    physical_floor = (1-center_cap/32)**2
    assert center_cap < 1 and physical_floor > F(1, 4)
    assert F(answer["upper"]) < F(1, 4)
    print("standalone substituted header", outside["word"], "bias floor above", F(31, 32)**2)


def noncommuting():
    target, meta, exact = sample((25, 0), (7, 24))
    for case in meta["tests"]:
        _, low, high = generated(target, case, meta, exact)
        sigma = 4*F(case["step"])
        assert sigma < 15
        # Equal energies and symmetry place a maximum at the middle price.
        # The two positive weighted singular values there are 20 and 15.
        exact_value = ((case["width"]-2)*sigma**2 + 70*sigma)/625
        assert low <= exact_value <= high
    print("noncommuting exact optimum enclosed at six headers")
    return meta, exact


def nearly_equal():
    unit = 1 << 60
    for small_first in (True, False):
        pair = [unit, unit+1] if small_first else [unit+1, unit]
        target, meta, exact = sample((pair[0], 0), (pair[1], 0), -60)
        case = meta["tests"][1]
        estimate, low, high = generated(target, case, meta, exact)
        sigma = 4*F(case["step"])
        exact_value = 63*sigma**2 + 2*sigma
        assert low <= exact_value <= high
        larger = F(unit+1, unit)
        other = (63*sigma**2 + 2*sigma*larger)/larger**2
        assert other < exact_value
        print("nearly equal signals", "exact maximizing price", int(small_first),
              "proposal", F(estimate["price"], cert.UNIT))


def last_mesh_cell():
    # At root=sqrt(t), the first orthogonal mode is active and the second is idle.
    # Pick a dyadic signal just across the endpoint derivative equality.
    r = 64
    second = 256
    _, base_meta, _ = sample((8, 0), (0, second))
    sigma = 4*F(base_meta["tests"][1]["step"])
    v = second/sigma
    denominator = 1 << 100

    def losses(u, root):
        shared = r-1 + root*u
        return shared/u**2 + 1/(root*u), 1 + shared/v**2

    def difference(u, root):
        d1, d2 = losses(u, root)
        return d1-d2

    lo, hi = 1, 32*denominator
    while hi-lo > 1:
        mid = (hi+lo)//2
        if difference(F(mid, denominator)/sigma, 1) < 0:
            hi = mid
        else:
            lo = mid
    first = hi
    u = F(first, denominator)/sigma
    root_lo, root_hi = 1-F(1, 1 << 46), F(1)
    assert root_lo*u > 1 and (1-root_lo**2)*v**2 < 1
    assert 1-root_lo**2 < F(1, cert.UNIT)
    assert difference(u, root_lo) > 0 > difference(u, root_hi)
    target, meta, exact = sample((first, 0), (0, second*denominator), -100)
    case = meta["tests"][1]
    assert 4*F(case["step"]) == sigma
    estimate, lower, upper = generated(target, case, meta, exact)
    for _ in range(125):
        root = (root_lo+root_hi)/2
        if difference(u, root) > 0:
            root_lo = root
        else:
            root_hi = root
    root = (root_lo+root_hi)/2
    t = root**2
    d1, d2 = losses(u, root)
    weighted = (t*u*u*d1 + (1-t)*v*v*d2)/(t*u*u+(1-t)*v*v)
    assert lower <= weighted <= max(d1, d2) <= upper
    print("interior optimum beyond last mesh point", "first numerator", first,
          "sigma", sigma, "proposal", F(estimate["price"], cert.UNIT))


def schur_and_gram():
    accepted = 0
    for a in range(-4, 8):
        for b in range(-6, 7):
            for c in range(-4, 8):
                mat = np.array([[a, b], [b, c]], dtype=object)
                if cert.passes(mat):
                    assert a > 0 and a*c > b*b
                    accepted += 1
    assert not cert.passes(np.array([[1, 0], [0, 1]], dtype=object))
    print("Schur test passed on", accepted, "of 1872 forms, each positive definite")

    near = (1 << 90)-1
    b = np.zeros((64, 64), dtype=object)
    b[0, 0] = near**2
    unit = F(1, 1 << 180)
    slack = 1 + F(1, 1 << 60)
    assert b[0, 0]*unit < 1
    assert cert.positive(b, unit, F(1), F(1), [F(1)]) is None
    assert cert.positive(b, unit, F(1), F(1), [slack]) == slack
    for free, priced in ((0, 32), (32, 0)):
        row = np.zeros(64, dtype=object)
        row[free], row[priced] = 1 << 31, -1
        b = row[:, None]*row
        endpoint = F(int(free == 32))
        adjacent = F(1, cert.UNIT) if endpoint == 0 else 1-F(1, cert.UNIT)
        assert cert.positive(b, F(1, 4), endpoint, F(1), [F(1)]) == 1
        assert cert.positive(b, F(1, 4), adjacent, F(1), [F(1)]) is None
    print("nearly singular cap and both endpoint supports checked")

    rng = Random(61225)
    mask = (1 << 24)-1
    data = np.array([[rng.choice([-1, 1])*(rng.choice([0, 1, mask]) << 72 |
                                          rng.getrandbits(72))
                      for _ in range(9)] for _ in range(17)], dtype=object)
    for y in (data, -data, data*0):
        matrix, _ = product.exact(y)
        for i in range(9):
            for j in range(9):
                assert matrix[i, j] == sum(int(row[i])*int(row[j]) for row in y)
    print("three signed integer Grams checked by scalar dot products")


def require_failure(kind, operation):
    try:
        operation()
    except kind as err:
        return str(err)
    raise AssertionError(f"expected {kind.__name__}")


def driver(meta, exact):
    def poll():
        pass

    saved = job.case_set(meta, exact, True, None, poll)
    changed = deepcopy(saved)
    changed[0]["numeric"].update(relative=-3, price=-1, rank=99)
    replayed = job.case_set(meta, exact, False, changed, poll)
    assert replayed[0]["numeric"]["relative"] == -3
    assert replayed[0]["cert"] == saved[0]["cert"]
    changed[0]["cert"]["upper"] = "-3"
    require_failure(AssertionError, lambda: job.case_set(meta, exact, False, changed, poll))
    print("stored numeric edits pass and a stored exact bound edit fails")

    _, large_meta, _ = sample((32, 0), (32, 0), 112)
    large = large_meta["tests"][1]
    assert large["available"]
    _, original_meta, _ = sample((32, 0), (32, 0))
    assert F(large["step"]) == (1 << 112)*F(original_meta["tests"][1]["step"])
    gram = cert.full(large_meta["small_gram"], float)
    _, q, x = cert.price(gram, 0, float(F(large["sigma2"])), 64)
    mesh_bits = [49-frexp(float(np.abs(a).max()))[1] for a in (q, x)]
    assert any(k < -50 or k > 160 for k in mesh_bits)
    require_failure(AssertionError, lambda: cert.estimate(large_meta, large))
    print("scale 2^112 passes the screen, proposed mesh exponents", *mesh_bits)

    _, far_meta, far_exact = sample((32, 0), (32, 0), 200)
    assert all(not case["available"] for case in far_meta["tests"])
    error = require_failure(KeyError, lambda: job.case_set(far_meta, far_exact, True, None, poll))
    assert error == "'word'"
    print("unavailable header triggers missing word in the driver")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print("Python", sys.version.split()[0], "NumPy", np.__version__)
    norm_screen()
    inadmissible_trial()
    meta, exact = noncommuting()
    nearly_equal()
    last_mesh_cell()
    schur_and_gram()
    driver(meta, exact)
    print("all review checks passed")
