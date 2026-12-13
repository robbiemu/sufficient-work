"""Post-query full-population control. Never imported by the issuing path."""
from fractions import Fraction as F
import math

import numpy as np

from bounds import Access, Bounds
from inputs import SCALED, digest, gate, iv, prior
from split_control import matched_split

# This earlier independent audit imports neither this reader nor its bounds.
audit = prior.load("native_audit", SCALED / "review/grants/audit.py")


def checked_dots(words, ki, scale):
    """Preserve the archive's int64 guard, tightening only its triangle bound.

    A rare tiny BF16 coordinate can force fine units on the whole matrix.
    Use per-column maxima and unbounded integer arithmetic for a second proof
    that every dot fits below 2^62 and every shifted difference fits int64.
    """
    qi, shift = audit.integer_operands(words)
    # Reject the unique asymmetric signed endpoint before either use of abs.
    floor = np.iinfo(np.int64).min
    assert qi.min() > floor and ki.min() > floor
    try:
        return audit.exact_dot(words, ki, scale)
    except AssertionError:
        assert int(np.abs(qi).max()) * int(np.abs(ki).max()) * 128 >= 2**62
        peaks = np.abs(ki).max(axis=0).astype(object)
        assert all(int(x) < 2**62 for x in np.abs(qi).astype(object) @ peaks)
        return qi @ ki.T, -(shift + scale)


def population(q, kw, vw, m, mpfr):
    ki, scale = audit.integer_operands(kw)
    words = (q.astype("<f4").view("<u4") >> 16).astype("<u2")
    assert np.array_equal(q, audit.read_bf16(words))
    dots, scale = checked_dots(words, ki, scale)
    ret = np.r_[0, m:len(kw)]
    tops = dots[:, ret].max(axis=1)
    origins = tops.astype(object) << (266 + scale)
    if mpfr is not None:
        lo, hi = audit.mpfr_reader(mpfr.resolve())(dots - tops[:, None], scale)
    else:
        lo, hi = prior.enclose_weights(dots.astype(object) << (266 + scale), origins)
    return ret, origins, lo, hi, audit.read_bf16(vw)


def realized(lo, hi, values, out):
    """A deterministic outward error observation, separate from issuance."""
    norm2 = np.maximum(0., iv.down(iv.norm_bounds(values)[0]**2))
    ratios = []
    for l, u, x in zip(lo, hi, out.astype(float)):
        z = values - x
        left, right = gate.vector_sum(l, u, iv.down(z), iv.up(z))
        residual = gate.box_norm(left, right)
        energy = gate.pslo(np.maximum(0., iv.down(l*norm2)))
        ratios.append(gate.upper_ratio(residual, gate.pslo(l), energy))
    return ratios


def audit_bounds(run, writer, lo, hi):
    # In a *separate* line cache, even decode proposals never bought live.
    access = Access(writer)
    box = Bounds(access, run.q, run.origins, run.log["phase"])
    ids = np.arange(1, run.m)
    cell = ids // run.width
    assert (box.hi[:, cell] >= hi[:, ids]).all() and (box.lo[:, cell] <= lo[:, ids]).all()
    assert np.array_equal(box.hi, run.b.hi) and np.array_equal(box.lo, run.b.lo)
    assert box.vmax**2 >= np.square(audit.read_bf16(writer.v[:run.m])).sum(axis=1).max()
    previous, results, caps = None, [], []
    for t in range(2):
        previous, a, b = box.refine(ids, t, previous)
        assert (a <= lo[:, ids]).all() and (b >= hi[:, ids]).all()
        results.append(dict(decoded=len(ids), min_upper_slack=float(np.min(b-hi[:, ids])),
                            min_lower_slack=float(np.min(lo[:, ids]-a))))
        caps.append(np.pad(b, ((0, 0), (1, 0))))
    return results, caps


def audit_bands(run, tape, marks, caps):
    """Recover every addressed stage and its cold backing lines independently."""
    m, width, page = run.m, run.width, run.access.page
    assigned = np.zeros(m, bool)
    seen = [assigned.copy(), assigned.copy()]
    P = max(64, 2*run.n.bit_length())
    for j, (active, rates, bought) in enumerate(run.bands):
        # Sufficient here because a nonintegral tick multiplied by 2^P
        # has magnitude below 2^53 and its ceiling is then exact.
        full = np.repeat(np.ldexp(np.ceil(np.ldexp(rates, P)), -P), width)
        yes, maybe = iv.up(marks) <= full, iv.down(marks) <= full
        for i in np.flatnonzero(yes != maybe):
            a, b = tape.interval(int(i), 192)
            assert b <= F(float(full[i])) or a > F(float(full[i]))
            yes[i] = b <= F(float(full[i]))
        yes[0] = False
        np.testing.assert_array_equal(bought, np.flatnonzero(yes & ~assigned))
        assigned |= yes
        low_cut = audit.cuts(run.tlo[active, j], run.thi[active, j], marks)[0]
        # Recompute actual conditional refinement addresses at both depths.
        stage2 = assigned & (caps[0][active] >= low_cut).any(axis=0)
        raw = stage2 & (caps[1][active] >= low_cut).any(axis=0)
        seen[0] |= stage2
        seen[1] |= raw
        if (full == 1).all():
            assert assigned[1:].all()
    assert set(np.flatnonzero(assigned)) == run.access.prefix_rows[0]
    assert set(np.flatnonzero(seen[0])) == run.access.prefix_rows[1]
    raw = set(np.flatnonzero(seen[1])) | set(run.retained)
    if run.log["issued"]:
        assert raw == set(run.access.key_rows)
        expected = (128 + 33024 + 2688 + 512 * (m//page) + ((4*(m//page)+127)//128)*128
                    + ((16*(m//width)+127)//128)*128 + 256*len(raw)
                    + 128*sum(mask.reshape(-1, 4).any(axis=1).sum() for mask in [assigned, seen[0]]))
        assert int(expected) == run.log["traffic"]["K_B"]
    assert run.log["regions_without_prefix"] == int((~assigned.reshape(-1, width).any(axis=1)).sum())
    return digest(np.packbits(assigned, bitorder="little"))


def event_replay(run, tape, lo, hi, values):
    m, n, ret = run.m, run.n, run.retained
    eligible = np.arange(m) != 0
    mass = run.log["grid"]
    starts = [F(x) for x in mass["start_fraction"]]
    for h in range(4):
        full_d = math.fsum(lo[h])
        assert float(starts[h]) <= full_d
        assert mass["paid_D_lo"][h] <= audit.weight_sum_exact(lo[h, ret])
        assert math.isclose(mass["paid_D_lo"][h], math.fsum(lo[h, ret]), rel_tol=1.e-11)
        assert mass["lower"][h] <= full_d and math.fsum(hi[h]) <= mass["upper"][h]
    thresholds = np.asarray([[float(x/d) for d in mass["divisors"]] for x in starts])
    assert np.array_equal(thresholds, run.nom)
    first_hit = np.full((4, m), 65535, dtype="<u2")
    first_heavy = np.full_like(first_hit, 65535)
    output = np.empty((4, 128), "<f4")
    live, stops, reached = np.ones(4, bool), [None]*4, [[] for _ in range(4)]
    w = .5 * (lo + hi)
    vmax = np.sqrt(np.max(np.einsum("ij,ij->i", values[:m], values[:m])))
    index, max_delta = 0, 0.
    passed = np.zeros(4, bool)
    for j, stage in enumerate(run.log["attempts"]):
        active = np.flatnonzero(live)
        assert active.tolist() == stage["active"]
        t = thresholds[:, j]
        a, b = np.nextafter(t, -math.inf), np.nextafter(t, math.inf)
        cuts = audit.cuts(a, b, tape)
        yes = audit.compare(lo[:, :m], hi[:, :m], *cuts) & eligible
        heavy = audit.compare(lo[:, :m], hi[:, :m], a[:, None], b[:, None]) & eligible
        assert np.all(~heavy | yes)
        for h, check in zip(active, stage["checks"], strict=True):
            reached[h].append(t[h])
            first_hit[h, yes[h] & (first_hit[h] == 65535)] = j
            first_heavy[h, heavy[h] & (first_heavy[h] == 65535)] = j
            ids = np.flatnonzero(yes[h])
            known = np.union1d(ret, np.flatnonzero(heavy[h]))
            light = np.flatnonzero(yes[h] & ~heavy[h])
            # A fresh full-length coefficient vector and an independent
            # contraction must reproduce all 128 emitted candidate words.
            coeff = np.zeros(n)
            coeff[known], coeff[light] = w[h, known], t[h]
            x = ((coeff @ values)/math.fsum(coeff)).astype("<f4")
            products = thresholds[h, first_hit[h, light]] * tape[light]
            guard = audit.independent_guard(w[h, known], values[known], values[light], products,
                                            t[h], vmax, x.astype(float), len(mass["divisors"]))
            assert abs(check["rms_upper"] - guard) < 1.e-8
            max_delta = max(max_delta, abs(check["rms_upper"] - guard))
            passed[h] = guard <= .05
            level, head, rows, hot, levels, candidate, stop = run.events[index]
            index += 1
            assert int(h) == head == check["head"] and j == level
            assert passed[h] == stop == check["passed"]
            np.testing.assert_array_equal(rows, ids)
            np.testing.assert_array_equal(hot, heavy[h, ids])
            np.testing.assert_array_equal(levels, first_hit[h, ids])
            np.testing.assert_array_equal(candidate.view("<u4"), x.view("<u4"))
            if passed[h]:
                live[h], stops[h], output[h] = False, j, x
    assert len(run.events) == index and stops == run.stops and run.log["issued"] == bool(not live.any())
    if not live.any():
        assert run.output.tobytes() == output.tobytes()
        assert set(ret) | set(np.flatnonzero((first_hit < 65535).any(axis=0))) == set(run.access.value_rows)
    return first_hit, first_heavy, reached, max_delta


def audit_run(run, writer, cold_visible, mpfr, split_state=None):
    """The read receipt and all four issued words are frozen before this call."""
    paid = run.tape.receipt()
    tape = run.tape.complete(run.m)
    marks = np.asarray(tape)
    assert np.array_equal(marks[run.proposed], run.marks)
    kw, vw = writer.k[:run.n], writer.v[:run.n]
    ret, origins, lo, hi, values = population(run.q, kw, vw, run.m, mpfr)
    assert np.array_equal(origins, run.origins) and np.array_equal(ret, run.retained)
    bounds, caps = audit_bounds(run, writer, lo, hi)
    proposals = audit_bands(run, tape, marks, caps)
    first, hot, reached, delta = event_replay(run, marks, lo, hi, values)
    terminal = np.array([a[-1] for a in reached])
    match = matched_split(
        run.q, kw, run.m, marks, origins, terminal,
        publication_pools=[s["pool"] for s in writer.seals], cold_visible=cold_visible,
        threshold_lows=iv.down(terminal), threshold_highs=iv.up(terminal),
        mark_lows=np.maximum(0., iv.down(marks)), mark_highs=np.minimum(1., iv.up(marks)),
        expected_hits=first < 65535, expected_heavy=hot < 65535, reached_tau=reached,
        outward_grid=True, fallback=not run.log["issued"], state=split_state)
    sentinel = max(map(len, reached))
    np.testing.assert_array_equal(match.first_entry, np.minimum(first, sentinel))
    np.testing.assert_array_equal(match.first_heavy_entry, np.minimum(hot, sentinel))
    assert match.ledger["V_B"] == run.log["traffic"]["V_B"]
    assert run.tape.receipt() == paid == run.log["random"]
    error = realized(lo, hi, values, run.output)
    if not run.log["issued"]:
        assert max(error) <= .00541
    missing = np.ones(run.n, bool)
    missing[list(run.access.key_rows)] = False
    unread = [float(math.fsum(u[missing])/math.fsum(l)) for l, u in zip(lo, hi)]
    assert all(x <= b for x, b in zip(unread, run.log["k3"]["upper"]))
    return dict(mpfr_bits=192 if mpfr else None, reached_head_levels=len(run.events),
                verified_candidate_words=128*len(run.events), verified_output_words=512,
                complete_mark_sha256=digest(marks), proposal_mask_sha256=proposals,
                bounds=bounds, guard_max_abs_difference=delta, realized_rms_upper=error,
                unread_key_mass=unread, checker_random=tape.receipt()), match.ledger
