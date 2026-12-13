"""Adversarial branch and growth fixtures with the actual paid controller."""
from fractions import Fraction as F
import json

import numpy as np

import issue
from calibrate import BANK, PHASES
from dyadic_index import Writer, Unsupported, layout
from inputs import decode, iv

PHASE = PHASES[-3]


def bf16(x):
    words = (x.astype("<f4").view("<u4") >> 16).astype("<u2")
    assert np.array_equal(x, decode(words))
    return words


def data(m):
    n = m+64
    k, v = np.zeros((2, n, 128))
    q = np.zeros((4, 128))
    q[:, 0] = 16.
    k[1:m, 0] = np.where(np.arange(1, m) % 2, -12., -11.75)
    k[1:m, 1] = np.where(np.arange(1, m) % 5, .25, -.25)
    v[1:m, 0] = 1.
    v[1:m, 1] = np.where(np.arange(1, m) % 2, -2., 2.)
    return q, bf16(k), bf16(v)


def store(kw, vw):
    w = Writer(len(kw), BANK.read_bytes(), (PHASE,))
    w.append(kw, vw)
    return w


def report(r):
    cost = r.log["traffic"]
    return dict(issued=r.log["issued"], stops=r.stops, reason=r.log["dense_reason"],
                raw_K_B=cost["K_terms_B"]["raw_keys"], K_B=cost["K_B"], V_B=cost["V_B"],
                rng_bits=r.log["random"]["random_bits"], refinements=r.counters["exact_mark_refinements"],
                rational_tests=r.counters.get("rational_mark_tests", 0),
                output_sha256=r.log["output_sha256"])


def nearest(x):
    approx = np.float32(float(x))
    candidates = [approx, np.nextafter(approx, np.float32(-np.inf)),
                  np.nextafter(approx, np.float32(np.inf))]
    best = min(candidates, key=lambda z: (abs(x - F(float(z))), int(z.view("u4")) & 1))
    return best if best != 0 else np.float32(0.)


def terminal_case(finite_limit):
    q, k, v = data(4096)
    w = store(k, v)
    saved = issue.LIMIT
    try:
        if not finite_limit:
            # Exercise the large-address branch without constructing 2^25 rows.
            issue.LIMIT = 0
        run = issue.Run(w, q, PHASE, 2026121117)
    finally:
        issue.LIMIT = saved
    assert run.log["grid"]["terminal_enabled"] and run.log["issued"]
    assert run.stops == [len(run.divisors)-1]*4
    assert run.counters["terminal_checks"] == 4
    assert not finite_limit or run.counters["early_checks"] == 20
    assert finite_limit or run.counters["rational_mark_tests"] > 0
    tape = np.asarray(run.tape.complete(w.m))
    scores = decode(k)[:, 0]*16./np.sqrt(128.)
    truth = np.exp(scores)
    ret = np.r_[0, w.m:w.n]
    assert (truth[ret] == 1.).all()
    v0 = decode(v)
    actual = (truth @ v0)/truth.sum()
    rms = np.sqrt(truth @ np.square(v0).sum(axis=1)/truth.sum())
    cells = []
    for j, h, rows, hot, first, x, ok in run.events:
        tau = run.grid[h][j]
        expected = truth[:w.m] >= float(tau)*tape
        expected[0] = False
        np.testing.assert_array_equal(np.flatnonzero(expected), rows)
        assert not hot.any() and ok == (j == run.stops[h])
        if ok:
            den = len(ret) + len(rows)*tau
            exact = [tau*int(a)/den for a in v0[rows].sum(axis=0)]
            check = np.array([nearest(a) for a in exact], dtype="<f4")
            assert check.tobytes() == run.output[h].tobytes()
            cells.append(len(rows))
    obs = np.linalg.norm(run.output.astype(float)-actual, axis=1)/rms
    assert min(cells) > 0 and max(obs) < .0468
    return dict(**report(run), hits=cells, max_error=float(max(obs)), divisors=list(run.divisors))


def fallbacks():
    q, k, v = data(128)
    k.fill(0)
    v.fill(0)
    w = store(k, v)

    def broken(count):
        raise OSError("test entropy failure")

    cases = dict(precision=issue.Run(w, q, PHASE, 77, precision_limit=1),
                 source=issue.Run(w, q, PHASE, bit_source=broken),
                 exhaustion=issue.Run(w, q, PHASE, 77))
    k[1, 0] = 1     # BF16 minimum subnormal
    k[2, 0] = 0x3f80
    v[2, 0] = 0x4000
    cases["range"] = issue.Run(store(k, v), q, PHASE, 77)
    for key, run in cases.items():
        assert not run.log["issued"]
        assert run.log["traffic"]["K_terms_B"]["raw_keys"] == run.n*256
        assert run.log["traffic"]["V_B"] == run.n*256
        assert run.log["traffic"]["K_B"]-run.n*256 == (
            run.log["sunk"]["K_B"]-run.log["sunk"]["K_terms_B"]["raw_keys"])
        if key != "range":
            assert not run.output.any()
        else:
            den = 191 + np.exp(16/np.sqrt(128.))
            ideal = 2*np.exp(16/np.sqrt(128.))/den
            assert np.max(abs(run.output[:, 0]-ideal)) < 1.e-6
    assert cases["precision"].log["random"]["precision_exits"] == 1
    assert cases["source"].log["random"]["entropy_failures"] == 1
    assert cases["exhaustion"].log["dense_reason"] == "grid exhaustion"
    assert cases["range"].log["dense_reason"] == "BF16 grid range"
    return {k: report(r) for k, r in cases.items()}


def overflow():
    # A finite purchased weight can be near DBL_MAX. Summing 4095 of
    # them into the raised start and dividing by 512 can exceed it.
    q = np.zeros((4, 128))
    q[:, :2] = (8000., 20.)
    k = np.zeros((4160, 128))
    k[0, :2] = k[4096:, :2] = -1.
    w = store(bf16(k), bf16(np.ones_like(k)))
    r = issue.Run(w, q, PHASE, 123)
    assert not w.disabled and r.log["dense_reason"] == "grid range"
    assert r.log["random"]["random_bits"] == 0
    assert r.log["traffic"]["K_terms_B"]["raw_keys"] == r.log["traffic"]["V_B"] == 4160*256
    assert np.all(r.output == 1.)
    return report(r)


def merge():
    q, k, v = data(16512)
    direct = store(k, v)
    w = Writer(len(k), BANK.read_bytes(), (PHASE,))
    w.append(k[:16320], v[:16320])
    w.append(k[16320:16448], v[16320:16448])
    w.append(k[16448:], v[16448:])
    assert not w.disabled and not direct.disabled and w.width == 8
    assert w.seals[1]["combine"] and w.seals[1]["old_node_read_B"] > 0
    for a, b, count in [(w.rails, direct.rails, w.m//w.page), (w.balls, direct.balls, w.m//w.page),
                        (w.nodes[PHASE], direct.nodes[PHASE], w.m//w.width),
                        *[(w.stages[t], direct.stages[t], w.m) for t in range(2)]]:
        np.testing.assert_array_equal(a[:count], b[:count])
    return dict(pools=[r["pool"] for r in w.seals], widths=[r["width"] for r in w.seals],
                old_node_read_B=w.seals[1]["old_node_read_B"])


def repeated_family():
    # Once page and region widths are even, these two eligible key types
    # determine all stored extrema, for every repetition count.
    q = np.zeros((4, 128))
    q[:, 0] = np.arange(1, 5)
    k, v = np.zeros((2, 192, 128))
    k[:, 0] = np.where(np.arange(192) % 2, .125, -.125)
    v[:, 0] = np.where(np.arange(192) % 2, -1., 2.)
    writer = store(bf16(k), bf16(v))
    assert not writer.disabled
    access = issue.Access(writer)
    ret = np.r_[0, 128:192]
    dots = issue.prior.exact_dots(q, decode(access.keys(ret)))
    origin = dots.max(axis=1)
    b = issue.Bounds(access, q, origin, PHASE)
    low, high = issue.prior.enclose_weights(dots, origin)
    assert np.all(1024 * high < 1025 * low)
    assert np.all(b.lo > 0.) and np.isfinite(b.hi).all()
    assert np.all(b.lo == b.lo[:, :1]) and np.all(b.hi == b.hi[:, :1])
    assert np.all(writer.nodes[PHASE][:32] == writer.nodes[PHASE][:1])
    floor, ceiling = min(float(low.min()), float(b.lo.min())), max(float(high.max()), float(b.hi.max()))
    ratio = F(ceiling)/F(floor)
    return dict(min_lower=floor, max_upper=ceiling,
                ratio_ceiling=issue.rounded_up(ratio),
                eventual_arm_from=1 + max(issue.LIMIT, int(2*issue.K*ratio)))


def run_all():
    half = F(1, 2)
    larger = half + F(1, 1 << 60)
    assert float(larger) == float(half)
    assert issue.exact_event(0, F(2), half, half, 384)
    assert not issue.exact_event(0, F(2), larger, larger, 384)
    assert issue.exact_event(1 << 266, F(2), half, half, 384)
    assert not issue.exact_event(-(1 << 266), F(2), half, half, 384)
    try:
        issue.exact_event(0, F(2), half, larger, 384)
    except Unsupported:
        pass
    else:
        raise AssertionError("must reject unresolved marks")
    scales = []
    for exponent in [14, 16, 20, 24, 28, 32, 40, 48]:
        n = (1 << exponent)+64
        m, width, page = layout(n)
        assert m == n-64 and width*width*256 == m and width <= page
        scales.append(dict(visible=n, width=width, pages=m//page, regions=m//width))
    return dict(terminal=terminal_case(True), exact_only=terminal_case(False),
                dense=fallbacks(), overflow=overflow(), merge=merge(), repeated=repeated_family(), layouts=scales)


if __name__ == "__main__":
    print(json.dumps(run_all(), sort_keys=True, indent=2))
