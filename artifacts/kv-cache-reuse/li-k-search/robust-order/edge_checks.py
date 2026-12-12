"""Boundary, signed-checkpoint, version lifetime, and exact arithmetic controls."""
from fractions import Fraction
from hashlib import sha256
import json
from math import lcm

import numpy as np

from storage import BF_UNIT, DIMENSION, SOURCE_ROW, Writer, directory
from reader import BoughtKeys, RankRoot, query
from chain_replay import cliff_parameters, fixture, independent_matrix
from observe import audit
from prefix_compare import passes_interval_test, price


def issue(rows, q, observer=True):
    writer = Writer()
    for row in rows:
        writer.append(row)
    source, index = writer.readers()
    output, stats = query(source, index, writer.handle, q)
    result = dict(reader=stats, bill=price(source, index),
                  first_three_words=[hex(int(w)) for w in output[:3]],
                  source_sha256=sha256(rows.tobytes()).hexdigest())
    if observer:
        result["dense_check"] = audit(rows, q, output)
    return output, result


def arithmetic():
    z, k = Fraction(1, 16384), Fraction(31, 32)
    # The true mass is at least 2^p exp(-1/32), with exp(-1/32) > 31/32.
    gamma = Fraction(32, 31 * 2**32)
    u = 1 + z + 2*gamma
    a = k*(1-z) - 2*gamma
    e = (1-k)**2 * (1+z) + 2*z + 7*gamma
    factor = lcm(u.denominator, a.denominator, e.denominator)
    assert passes_interval_test(int(u*factor), int(e*factor), int(a*factor))
    # Integer check of the tighter displayed endpoint, 0.038188.
    def smaller_than(target):
        squared1, squared2 = u*e/a**2, u/(65536*a)
        slack = target**2-squared1-squared2
        return slack >= 0 and slack**2 >= 4*squared1*squared2
    assert smaller_than(Fraction(38188, 1000000))
    return dict(U_bound_over_F=str(u), A_bound_over_F=str(a), E_bound_over_F=str(e),
                maximum_gamma=str(gamma), final_RMS_bound_below="0.038188")


def snapshot_checks():
    rows = fixture(259)
    writer = Writer()
    q = (BF_UNIT, -BF_UNIT, *(BF_UNIT for _ in range(126)))
    pinned = old_output = old_root = None
    visible = []
    for count, row in enumerate(rows, start=1):
        writer.append(row)
        if count == 130:
            pinned = writer.pin()
            s, i = writer.readers()
            _, entries = directory(pinned, i)
            old_root = entries[0][2]
            old_output, _ = query(s, i, pinned, q)
        if count in (130, 191, 255, 256, 259):
            _, index = writer.readers()
            _, entries = directory(writer.handle, index)
            visible.append([count, entries[0][2], old_root in writer.arena.extents])
    assert all(base == old_root for count, base, _ in visible if count < 256)
    assert all(live for _, _, live in visible)
    s, i = writer.readers()
    again, _ = query(s, i, pinned, q)
    assert np.array_equal(old_output, again)
    live_pinned = writer.arena.resident
    writer.release(pinned)
    assert pinned not in writer.arena.extents and old_root not in writer.arena.extents
    s, i = writer.readers()
    new_output, _ = query(s, i, writer.handle, q)
    try:
        directory(pinned, i)
    except IndexError:
        pass
    else:
        raise AssertionError("a released directory remained readable")
    return dict(old_n=130, new_n=259, old_directory=pinned, old_first_root=old_root,
                visible_first_root_and_old_root_liveness=visible,
                bytes_reclaimed=live_pinned-writer.arena.resident,
                old_result=audit(rows[:130], q, again), new_result=audit(rows, q, new_output),
                writer_after_release=writer.receipt())


def signed_prefixes():
    rng = np.random.default_rng(62341)
    rows = fixture(256)
    choices = np.array([0, 1, 0x8001, 0x7f7f, 0xff7f, 0x3f80, 0xc000], dtype="<u2")
    rows["value"] = choices[rng.integers(len(choices), size=(len(rows), DIMENSION))]
    writer = Writer()
    for row in rows:
        writer.append(row)
    source, index = writer.readers()
    _, entries = directory(writer.handle, index)
    root = RankRoot(entries[0], 0, source, index, (0,)*DIMENSION, BoughtKeys(source, len(rows)))
    keys, _ = independent_matrix(rows["key"])
    vals, shift = independent_matrix(rows["value"])
    order = np.lexsort((keys.sum(axis=1, dtype=object), keys[:, 0]))
    exact = np.vstack((np.zeros(DIMENSION, dtype=object), np.cumsum(vals[order], dtype=object, axis=0)))
    exact *= 1 << shift
    for r in range(len(exact)):
        assert np.array_equal(root.prefix(r), exact[r])
    for _ in range(300):
        a, b = sorted(rng.integers(len(exact), size=2))
        assert np.array_equal(root.range_sum(int(a), int(b)), exact[b] - exact[a])
    assert max(root.widths) >= 32
    return dict(prefixes=len(exact), intervals=300, maximum_signed_field_bytes=max(root.widths))


def controls():
    out = {}
    two = np.zeros(2, dtype=SOURCE_ROW)
    two["key"][1, 0] = two["value"][1, 0] = 0x3F80
    for bits in (951, 1300):
        words, checked = issue(two, (1 << bits, *(0,) * 127))
        assert words[0] == 0x3F800000 and not np.any(words[1:])
        span = checked["dense_check"]["score_span_approx"]
        assert isinstance(span, float if bits == 951 else str)
        out[f"wide_query_observer_{bits}_bits"] = checked
    flat = np.zeros(257, dtype=SOURCE_ROW)
    qzero = (0,) * DIMENSION
    _, out["zero_RMS"] = issue(flat.copy(), qzero)
    flat["value"][0, :2] = (0x0001, 0x8001)
    flat["value"][1, 2] = 0x7f7f
    flat["value"][2, 2] = 0xff7f
    words, out["signed_subnormal_and_max_cancellation"] = issue(flat, qzero)
    assert words[:3].tolist() == [0xff, 0x800000ff, 0]
    tiny = np.zeros(2, dtype=SOURCE_ROW)
    tiny["key"][1, 0] = 0xbf80
    tiny["value"][1, 0] = 0x3f80
    words, out["all_positive_energy_below_observer_weight_grid"] = issue(
        tiny, (2048 * BF_UNIT, *(0,)*127))
    assert not np.any(words)
    count, a, k = cliff_parameters()
    cliff = np.zeros(count, dtype=SOURCE_ROW)
    cliff["key"][a+k:, 0] = 0xbf80
    cliff["value"][a:a+k, 0] = 0x3f80
    words, out["rare_value_at_score_cliff"] = issue(cliff[::-1].copy(), (512*BF_UNIT, *(0,)*127))
    assert words[0] != 0
    q = (1 << 704, *[(1 if j % 2 else -1) * BF_UNIT for j in range(127)])
    _, out["mixed_sign_705bit_query"] = issue(fixture(257), q)
    # True normalized output is tanh(s/2) for s = 2^16384/(2^133 sqrt(128)).
    # It is within 2 exp(-s) of +1, with true RMS exactly one.
    far = np.zeros(256, dtype=SOURCE_ROW)
    far["key"][128:, 0] = 0x3f80
    far["value"][:128, 0] = 0xbf80
    far["value"][128:, 0] = 0x3f80
    words, huge = issue(far, (1 << 16384, *(0,)*127), observer=True)
    assert words[0] == 0x3f800000 and not np.any(words[1:])
    for key in ("reference_dot", "witness_lower_dot"):
        huge["reader"][key + "_bits"] = huge["reader"].pop(key).bit_length()
    huge.update(query_magnitude_bits=16385, true_RMS=1, error_below="2 exp(-2^16384/(2^133 sqrt(128)))")
    out["unbounded_score_span_cutoff"] = huge
    t = np.iinfo(np.int64).max
    qn = np.asarray([int(t) if j%2 == 0 else -int(t) for j in range(128)], dtype=np.int64)
    w1, r1 = issue(fixture(257), qn)
    w2, r2 = issue(fixture(257), tuple(map(int, qn)))
    assert np.array_equal(w1, w2) and r1 == r2
    out["numpy_integer_query"] = r1
    # Every true score is zero. The two correlated residuals defeat independent boxes.
    bad = np.zeros(4096, dtype=SOURCE_ROW)
    bad["key"][:, 0] = 0x3000 + np.arange(4096)
    sign = np.where(np.arange(4096) % 2 == 0, 0x3f80, 0xbf80)
    bad["key"][:, 1] = bad["key"][:, 2] = sign
    bad["value"][:, 0] = sign
    words, out["flat_scores_cross_coordinate_box_failure"] = issue(
        bad, (0, 128*BF_UNIT, -128*BF_UNIT, *(0,)*125))
    assert out["flat_scores_cross_coordinate_box_failure"]["reader"]["branch"] == "dense_after_key_budget"
    assert not np.any(words)
    return out


def main():
    report = dict(frozen_grid=arithmetic(), pin_and_carry=snapshot_checks(),
                  signed_sums=signed_prefixes(), numeric_and_failure=controls())
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
