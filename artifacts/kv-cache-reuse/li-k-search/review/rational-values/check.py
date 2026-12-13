"""Independent exact checks of the rational-value attention issuer.

Runs are contiguous, identical original rows. A stratified rank sample implements
a genuine deterministic relative counter for closed halfspaces on collinear keys.
The full general-dimensional geometry compiler is outside this finite check.
"""

import hashlib
import json
import struct
from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from math import isqrt, lcm

D = 128
T = 10
L = 1024
UNIT = 1 << 224


def dyadic(e):
    return F(1 << max(e, 0), 1 << max(-e, 0))


def width(raw):
    n, d = raw
    assert d > 0
    return max(1, abs(n).bit_length(), d.bit_length())


@cache
def label(raw):
    """Bisection on the entire allowed exponent range, then a signed quotient."""
    n, d = raw
    b = width(raw)
    if n == 0:
        return None
    low, high = -b, b
    while low + 1 < high:
        mid = (low + high) // 2
        if abs(n) << max(-mid, 0) >= d << max(mid, 0):
            low = mid
        else:
            high = mid
    mantissa = (abs(n) << max(T - low, 0)) // (d << max(low - T, 0))
    assert 1 << T <= mantissa < 2 << T
    return low, mantissa if n > 0 else -mantissa


def representative(tag):
    return F(0) if tag is None else tag[1] * dyadic(tag[0] - T)


def as_integer(tag, b):
    if tag is None:
        return 0
    e, signed_mantissa = tag
    assert 0 <= e + b <= 2 * b - 1
    result = signed_mantissa << (e + b)
    assert abs(result) < 1 << (2 * b + T)
    return result


def raw_value(x, factor=1):
    return x.numerator * factor, x.denominator * factor


def boundary_labels():
    checked = 0
    exponents = (-151, -2, 0, 8, 197)
    for e in exponents:
        for j in range(1024, 2049):
            for direction in (-1, 0, 1):
                mag = dyadic(e - T) * (j + direction * dyadic(-33))
                if j == 1024 and direction < 0:
                    expected_e, expected_j = e - 1, 2047
                elif j == 2048 and direction >= 0:
                    expected_e, expected_j = e + 1, 1024
                else:
                    expected_e, expected_j = e, j - int(direction < 0)
                for sign in (-1, 1):
                    x = sign * mag
                    raw = raw_value(x, 105)
                    expected = (expected_e, sign * expected_j)
                    assert label(raw) == label(raw_value(x)) == expected
                    rep = representative(expected)
                    assert abs(x - rep) <= abs(x) / 1024
                    assert abs(rep) <= abs(x)
                    assert F(as_integer(expected, width(raw)), 1 << (width(raw) + T)) == rep
                    checked += 1
    assert label((0, 1 << 900)) is None
    label.cache_clear()
    return {"signed_transition_tests": checked, "exponents": list(exponents),
            "exact_boundary_mantissas_per_exponent": 1025}


def lattice_word(y, b):
    step = dyadic(-b - 20)
    cap = 1 << (2 * b + 20)
    q = min(F(cap), max(F(-cap), y / step))
    below = q.numerator // q.denominator
    return min((below, min(below + 1, cap)), key=lambda k: (abs(q - k), k % 2))


def packet(words, b):
    """Four words form a whole-byte group at every allowed width."""
    assert len(words) == D and b >= 1
    header = bytearray()
    high = b
    while high:
        high, digit = divmod(high, 128)
        header.append(digit + (128 if high else 0))
    w = 2 * b + 22
    base = 1 << w
    body = bytearray()
    for offset in range(0, D, 4):
        group = 0
        for x in words[offset:offset + 4]:
            assert -(base // 2) <= x < base // 2
            group = group * base + (x if x >= 0 else base + x)
        body.extend(group.to_bytes(w // 2, "big"))
    data = bytes(header + body)

    # Decode from the MSB of each successive byte, independent of group packing.
    end = 0
    b_dec = 0
    while True:
        byte = data[end]
        b_dec |= (byte & 127) << (7 * end)
        end += 1
        if byte < 128:
            break
    bits_per_word = 2 * b_dec + 22
    decoded = []
    pending = available = 0
    for octet in data[end:]:
        pending = (pending << 8) | octet
        available += 8
        if available >= bits_per_word:
            available -= bits_per_word
            field = pending >> available
            pending &= (1 << available) - 1
            top_bit = 1 << (bits_per_word - 1)
            decoded.append((field & (top_bit - 1)) - (field & top_bit))
    assert available == 0 and pending == 0 and b_dec == b and decoded == words
    assert len(data) == len(header) + D * w // 8
    return {"b": b, "header_hex": header.hex(), "word_bits": w, "bytes": len(data),
            "sha256": hashlib.sha256(data).hexdigest()}


def grid_cases():
    packets = []
    for b in (1, 2, 3, 4, 127, 128, 129, 16383, 16384):
        end = 1 << (2 * b + 20)
        vals = [end, -end, end - 1, -end + 1, 1, 0, -1, 2] * 16
        shorter_max = (1 << ((2 * b + 21) - 1)) - 1
        assert end == shorter_max + 1 and -end == -shorter_max - 1
        packets.append(packet(vals, b))

    # Each coordinate is +v or -v on one row and zero elsewhere. All scores tie.
    # A genuine original nonzero value is slightly larger than the nominal gap a.
    b = 220
    a, s = dyadic(-b), dyadic(-b - 20)
    v = F(1, (1 << b) - 1)
    assert width(raw_value(v)) == b
    n = 1 << 22
    o = v / n
    assert s / 4 < o < s / 2
    z = (o + s / 4 + s / 2) / 2
    assert abs(z - o) < s / 4
    assert lattice_word(z, b) == 1 and lattice_word(-z, b) == -1
    ratio = (s - o) * isqrt(n) / v
    limit = 3 * dyadic(-11)
    assert limit - ratio == dyadic(-b - 9)
    n_true = 1 << 21
    o_true = v / n_true
    assert lattice_word(o_true, b) == 1
    true_ratio_sq = (s - o_true)**2 * n_true / v**2
    assert dyadic(-21) * (1 - dyadic(-b + 1))**2 == true_ratio_sq

    # All weights one before the common staircase factor. Full cuts have exact counts.
    n_rare = 1 << 1000
    y_rare = representative(label(raw_value(v))) / n_rare
    assert lattice_word(y_rare, b) == 0 and v**2 / n_rare > 0
    assert lattice_word(F(0), b) == 0
    assert struct.pack(">f", 2.0**-200) == bytes(4)
    assert dyadic(-200) < dyadic(-150) and dyadic(-149) > 2 * dyadic(-200)
    return {"word_packets": packets, "near_sharp_family_width": b,
            "additive_limit_minus_attained": str(limit - ratio),
            "true_grid_attained_squared_over_limit_squared": str(true_ratio_sq / dyadic(-21)),
            "rare_flat_prefix_log2": 1000, "rare_RMS_positive": True,
            "rare_exact_squared_relative_error": "2^-1000", "binary32_tiny_word": "00000000"}


def additive_and_ties():
    # Include clamping from outside both ends, ties at zero, and both signs.
    clipped_cases = additive_cases = tie_cases = 0
    for b in (1, 17, 129):
        step = dyadic(-b - 20)
        cap = (1 << b) / step
        for center in (F(0), F(1), F(-1), cap, -cap):
            for off in range(-12, 13):
                u = center + F(off, 8)
                if abs(u) > cap:
                    continue
                for delta in (F(-1, 4), dyadic(-41) - F(1, 4), F(0),
                              F(1, 4) - dyadic(-41), F(1, 4)):
                    z = u + delta
                    projected = min(cap, max(-cap, z))
                    clipped_cases += projected != z
                    k = lattice_word(z * step, b)
                    assert abs(projected - u) <= F(1, 4)
                    assert (k - u)**2 <= F(9, 4) * abs(u)
                    if u == 0:
                        assert k == 0
                    additive_cases += 1

    # Exactly one original coordinate can be 1; a zero numerator with a wide
    # denominator sets the full prefix's scale, without changing physical RMS.
    b = 171
    n = 1 << (b + 21 + 79)
    step = dyadic(-b - 20)
    assert width((0, 1 << (b - 1))) == b
    for base in (0, 1, 2, 3, (1 << 113) - 1, 1 << 113):
        for sign in (-1, 1):
            for off in (-1, 0, 1):
                nonzeros = ((2 * base + 1) << 79) + off
                y = F(sign * nonzeros, n)
                assert y / step == sign * (F(2 * base + 1, 2) + F(off, 1 << 80))
                nearest = base + int(off > 0 or (off == 0 and base % 2))
                assert lattice_word(y, b) == sign * nearest
                tie_cases += 1
    return {"scalar_additive_checks": additive_cases, "clamped_approximation_checks": clipped_cases,
            "original_flat_halfway_and_neighbor_checks": tie_cases}


def ceilq(x):
    return -(-x.numerator // x.denominator)


def small_exp(x):
    """Alternating bounds for exp(-x) with 0 <= x <= 1/2, then outward dyadics."""
    assert 0 <= x <= F(1, 2)
    total = term = F(1)
    for k in range(1, 65):
        term *= -x / k
        total += term
    low = total + term * -x / 65
    return int(low * UNIT), ceilq(total * UNIT)


@cache
def physical(gap):
    """A rational enclosure of exp(-gap/sqrt(128)), using no floating point."""
    assert gap >= 0
    if not gap:
        return UNIT, UNIT
    root = isqrt(D * UNIT**2)
    lo_x, hi_x = gap * UNIT / (root + 1), gap * UNIT / root
    levels = 0
    while hi_x > F(1, 2):
        lo_x /= 2
        hi_x /= 2
        levels += 1
    low = small_exp(hi_x)[0]
    high = small_exp(lo_x)[1]
    for _ in range(levels):
        low = low * low // UNIT
        high = -(-high * high // UNIT)
    assert 0 <= low <= high <= UNIT
    return low, high


@cache
def staircase(p):
    base_lo, base_hi = physical(F(1, 32))
    low = high = UNIT
    scale = 1 << p
    levels = [scale]
    for _ in range(512 * p):
        low = low * base_lo // UNIT
        high = -(-high * base_hi // UNIT)
        assert (high - low) * scale <= UNIT
        g = low * scale // UNIT
        assert 0 <= g <= levels[-1] and high * scale - g * UNIT <= 2 * UNIT
        levels.append(g)
    return levels


@cache
def ranks(m, upper):
    # Two legal samples that resolve exact rank midpoints in opposite directions.
    return tuple(((2 * j + 1) * m + (2 * L - 1 if upper else 2 * L)) // (2 * L)
                 for j in range(L))


@cache
def count(m, hits, prefix, upper):
    assert 0 <= hits <= m
    if m <= L:
        return hits * L
    sample = ranks(m, upper)
    s = (bisect_right(sample, hits) if prefix else L - bisect_right(sample, m - hits))
    assert 2 * abs(m * s - hits * L) <= m
    value = m * s if s > L // 2 else hits * L
    assert 0 <= value <= m * L and 512 * abs(value - hits * L) <= hits * L
    return value


def counter_cases():
    tests = 0
    deviations = 0
    for m in (1025, 2047, 4096, 8192):
        for upper in (False, True):
            rs = ranks(m, upper)
            assert 1 <= rs[0] and rs[-1] <= m and len(set(rs)) == L
            for prefix in (False, True):
                for hits in range(m + 1):
                    estimate = count(m, hits, prefix, upper)
                    deviations += estimate != hits * L
                    tests += 1
    return {"oriented_rank_cases": tests, "nonexact_counts": deviations,
            "strata": L, "population_sizes": [1025, 2047, 4096, 8192]}


@cache
def key(t):
    # Sixty-three pairs have the same t slope and different constant terms.
    out = []
    for j in range(63):
        slope = F(2 * j + 3, 2 * j + 5)
        out.extend((F(1, j + 2) + t * slope, F(1, j + 3) + t * slope))
    return tuple(out) + (F(5, 7) + t / 17, F(-3, 19) + t / 23)


def qvector(slope):
    out = []
    for j in range(63):
        qj = F((1 << (71 + j)) + j + 1, 3 * j + 7)
        out.extend((qj, -qj))
    # The last two t contributions are slope/2 each.
    return tuple(out) + (F(17 * slope, 2), F(23 * slope, 2))


def blocks(runs):
    n = sum(m for m, _, _ in runs)
    sizes = [1 << j for j in reversed(range(n.bit_length())) if n & (1 << j)]
    index = used = 0
    result = []
    for size in sizes:
        left = size
        sliced = []
        while left:
            m, t, row = runs[index]
            take = min(m - used, left)
            sliced.append((take, t, row))
            left -= take
            used += take
            if used == m:
                index += 1
                used = 0
        result.append((size, sliced))
    assert index == len(runs) and used == 0
    return result


def upper_ppm(sq):
    return isqrt((sq.numerator * 10**12 - 1) // sq.denominator) + 1 if sq else 0


@dataclass(frozen=True)
class Prefix:
    runs: tuple
    blocks: tuple
    size: int
    value_width: int
    memberships: int
    directory_count: int


def build(runs, signed_sample_ties=False):
    n = sum(m for m, _, _ in runs)
    b = max(width(raw) for _, _, row in runs for raw in row)
    by_block = []
    memberships = directories = 0
    for size, group_rows in blocks(runs):
        profile = Counter()
        coords = [defaultdict(Counter) for _ in range(D)]
        for m, t, row in group_rows:
            assert len(row) == D
            profile[t] += m
            for k, raw in enumerate(row):
                coords[k][label(raw)][t] += m
        assert sum(profile.values()) == size
        assert all(sum(sum(rr.values()) for rr in groups.values()) == size for groups in coords)
        memberships += size * (D + 1)
        directories += 1 + sum(map(len, coords))
        frozen_coords = []
        for groups in coords:
            fields = []
            for tag, rr in groups.items():
                favor_prefix = not signed_sample_ties or (tag is not None and tag[1] > 0)
                fields.append((tag, favor_prefix, tuple(sorted(rr.items()))))
            frozen_coords.append(tuple(fields))
        by_block.append((size, tuple(sorted(profile.items())), tuple(frozen_coords)))
    assert memberships == 129 * n
    return Prefix(tuple(runs), tuple(by_block), n, b, memberships, directories)


def issue(index, slope):
    """Use the closed cuts and the samples of a previously built collinear index."""
    n, b = index.size, index.value_width
    runs = index.runs
    p = n.bit_length() + 32
    g = staircase(p)
    q = qvector(slope)
    params = sorted({t for _, t, _ in runs})
    dots = {t: sum(u * v for u, v in zip(q, key(t))) for t in params}
    assert all(dots[t] - dots[params[0]] == slope * (t - params[0]) for t in params)
    a_star = max(dots.values())
    gaps = {t: a_star - dots[t] for t in params}
    first = {t: max(1, ceilq(32 * gap)) for t, gap in gaps.items()}
    admissions = sorted(j for j in set(first.values()) if j < len(g))
    # Right-endpoint weights encode every cut, including exact closures and the tail.
    coeff = {j: g[j] - (g[admissions[i + 1]] if i + 1 < len(admissions) else 0)
             for i, j in enumerate(admissions)}
    assert all(c >= 0 for c in coeff.values())
    numerator = [0] * D
    denominator = changed = 0
    representative_unit = dyadic(-b - T)
    for _, profile, coords in index.blocks:
        def mass(counts, upper):
            nonlocal changed
            m = sum(pop for _, pop in counts)
            total = 0
            for j, c in coeff.items():
                hits = sum(pop for t, pop in counts if first[t] <= j)
                value = count(m, hits, slope < 0, upper)
                changed += value != L * hits
                total += c * value
            return total

        denominator += mass(profile, False)
        for k, groups in enumerate(coords):
            for tag, favor_prefix, counts in groups:
                numerator[k] += as_integer(tag, b) * mass(counts, favor_prefix)
                assert abs(numerator[k]) <= (1 << (2 * b + T)) * n * L * (1 << p)
    assert denominator > 0
    ys = [representative_unit * F(v, denominator) for v in numerator]
    words = [lattice_word(y, b) for y in ys]
    phys_num = [[F(0), F(0)] for _ in range(D)]
    phys_den = [0, 0]
    energy_lo = F(0)
    for m, t, row in runs:
        lo, hi = physical(gaps[t])
        phys_den[0] += m * lo
        phys_den[1] += m * hi
        for k, raw in enumerate(row):
            v = F(*raw)
            terms = (m * lo * v, m * hi * v)
            phys_num[k][0] += min(terms)
            phys_num[k][1] += max(terms)
            energy_lo += m * lo * v**2

    def squared_error(xs):
        sq = F(0)
        for (lo, hi), x in zip(phys_num, xs):
            corners = [num / den for num in (lo, hi) for den in phys_den]
            sq += max(abs(x - min(corners)), abs(x - max(corners)))**2
        if not energy_lo:
            assert not sq
            return F(0)
        return sq * phys_den[1] / energy_lo

    y_sq = squared_error(ys)
    x_sq = squared_error([j * dyadic(-b - 20) for j in words])
    assert y_sq < F(9, 1000)**2 and x_sq < F(19, 1000)**2
    return words, {"n": n, "logical_memberships": index.memberships, "directories_plus_allrow": index.directory_count,
                   "block_sizes": [size for size, _, _ in index.blocks], "rounded_packet": packet(words, b),
                   "closed_cut_entries": [first[t] for t in params],
                   "nonexact_count_calls": changed, "input_widths": {
                       "query": max(width(raw_value(v)) for v in q),
                       "key": max(width(raw_value(v)) for t in params for v in key(t)), "value": b},
                   "clipped": sum(abs(y) > 1 << b for y in ys),
                   "unrounded_relative_upper_ppm": upper_ppm(y_sq),
                   "rounded_relative_upper_ppm": upper_ppm(x_sq)}


def sampled_cases():
    b = 137
    extreme = (1 << b) - 1
    alt = tuple((extreme if i % 2 == 0 else -extreme, 1) for i in range(D))
    runs = [(4116, F(0), alt), (4076, F(1000), alt)]
    ends, clipping = issue(build(runs), -1)
    assert count(8192, 4116, True, False) == 514 * 8192
    assert count(8192, 4116, True, True) == 515 * 8192
    assert clipping["clipped"] == D
    assert ends == [(1 if i % 2 == 0 else -1) * (1 << (2 * b + 20)) for i in range(D)]
    clipping["dense_sample_hits_denominator_and_groups"] = [514, 515]

    signed = tuple((-1)**k * F(2 * k + 1, 3 * k + 21) * dyadic(k % 13 - 6) for k in range(D))
    plus = tuple(raw_value(v) for v in signed)
    minus = tuple(raw_value(-v, 41) for v in signed)
    cancelling = [(4116, F(0), plus), (4076, F(1000), plus),
                  (4116, F(0), minus), (4076, F(1000), minus)]
    cancel_index = build(cancelling, signed_sample_ties=True)
    cancel_words, cancel = issue(cancel_index, -1)
    assert all(F(*left) == -F(*right) != 0 for left, right in zip(plus, minus))
    assert all(word > 0 for word in cancel_words)
    assert cancel_words == [lattice_word(abs(representative(label(field))) / 1028, cancel_index.value_width)
                            for field in plus]
    cancel["exact_true_mean"] = "zero in all 128 coordinates"
    cancel["pre_round_formula"] = "absolute representative / 1028"
    cancel["positive_issued_coordinates"] = sum(w > 0 for w in cancel_words)

    # Another prefix has noncollinear values and high-denominator collinear keys.
    # Two signs of the query make opposite keys the shared global maximizers.
    eps = F(1, (1 << 187) + 19)
    spec = [(783, F(1, 32)), (1915, F(1, 32) - eps), (601, F(0)), (1729, F(5, 3)),
            (1093, F(1, 32) + eps), (1277, F(3, 4)), (811, F(79, 11)), (1805, F(0)),
            (1008, F(5, 3)), (955, F(79, 11)), (1021, F(3, 4)), (1231, F(1, 32))]
    runs = []
    for h, (m, t) in enumerate(spec):
        row = []
        for k in range(D):
            phase = (h + k // 11) % 4
            if k % 11 == 0:
                raw = (0, (1 << 219) + 37) if phase == 1 else ((-1)**phase, 7 + 2 * phase)
            elif k % 11 == 1:
                raw = ((1 if phase <= 1 else -1) * ((1 << 151) + k), 1009 + phase)
            else:
                raw = ((-1)**phase * (k + 7) * (1027 + (phase % 2)), 1009 * (3 + k % 5))
            row.append(raw)
        runs.append((m, t, tuple(row)))
    index = build(runs)
    words1, first = issue(index, -1)
    slope2 = 1 if words1[0] else -2
    words2, follow = issue(index, slope2)
    assert slope2 == 1 and words1 != words2
    assert first["nonexact_count_calls"] and follow["nonexact_count_calls"]
    assert first["input_widths"]["value"] == follow["input_widths"]["value"] == 220
    assert first["closed_cut_entries"][:4] == [1, 1, 1, 2]
    assert len(first["block_sizes"]) > 1 and len(set(words1)) > D // 2
    return {"actual_sample_extreme_clamp": clipping, "signed_zero_mean": cancel, "nonflat_head": first,
            "word_selected_second_query": follow}


def online_cases():
    # A binary counter over raw row IDs. Old block labels and widths are immutable.
    zero_widths = {8: 126, 16: 127, 32: 128, 64: 263}
    forest = {}
    multiplicities = Counter()
    b = source_fields = snapshots = width_changes_without_rebuild = 0
    source_denominators = set()
    for i in range(81):
        prime_like = 1009 + 2 * i
        raw = ((-1)**i * (23 + i), prime_like)
        if i in zero_widths:
            raw = (0, 1 << (zero_widths[i] - 1))
        row = tuple((raw if k % 5 else (3 * raw[0], 3 * raw[1])) for k in range(D))
        new_b = max(b, max(map(width, row)))
        source_denominators.update(d for _, d in row)
        labels = tuple(label(field) for field in row)
        carry = [(i, labels, new_b)]
        level = 0
        while level in forest:
            carry = forest.pop(level) + carry
            level += 1
        unchanged = tuple(forest.values())
        if new_b > b and unchanged:
            width_changes_without_rebuild += 1
            for rows in unchanged:
                for _, old, old_b in rows:
                    for tag in old:
                        assert as_integer(tag, new_b) == as_integer(tag, old_b) << (new_b - old_b)
        for row_id, _, _ in carry:
            multiplicities[row_id] += 1
        forest[level] = carry
        b = new_b
        n = i + 1
        assert sum(map(len, forest.values())) == n
        assert sorted(len(rows) for rows in forest.values()) == [1 << h for h in sorted(forest)]
        assert all(value <= n.bit_length() for value in multiplicities.values())
        source_fields += len(row)
        snapshots += 1
    assert snapshots == 81 and b > 150 and width_changes_without_rebuild >= 2
    # Source denominator LCM is computed here only as a truth-side comparison.
    den_bits = lcm(*source_denominators).bit_length()
    assert den_bits > b + T + 1
    return {"snapshots": snapshots, "width_rises_with_immutable_blocks": width_changes_without_rebuild,
            "logical_memberships": 129 * snapshots, "source_coordinates": source_fields,
            "largest_row_build_count": max(multiplicities.values()), "total_rebuild_row_visits": sum(multiplicities.values()),
            "final_value_width": b, "dyadic_denominator_bits": b + T + 1,
            "input_denominator_lcm_bits_for_comparison_only": den_bits}


def all_distinct_groups():
    # Every observed group has one row. Scanning its directory is linear in m.
    m = 513
    for k in range(D):
        group = []
        for i in range(m):
            e = (i + k) % m - m // 2
            v = (-1 if (i + k) % 3 else 1) * dyadic(e)
            group.append(label(raw_value(v)))
        assert len(set(group)) == m
    return {"rows": m, "width": m // 2 + 1, "counts_per_coordinate": m,
            "label_directory_entries": D * m, "total_row_memberships": (D + 1) * m}


def main():
    eta, alpha, lam = F(1, 512), F(1, 256), dyadic(-31)
    # Tighter rational estimates, via squaring; no floating arithmetic enters the bounds.
    root_lam, root_grid = F(21580, 10**9), F(690534, 10**9)
    assert root_lam**2 >= lam and root_grid**2 >= dyadic(-21)
    pre = dyadic(-10) + (alpha + root_lam + 2 * eta) / ((1 - eta) * (1 - alpha - lam))
    final = 2 * pre + root_grid
    assert pre < F(9, 1000) and final < F(19, 1000)
    return {"constants": {"pre_round_upper": str(pre), "issued_upper": str(final)},
            "labels": boundary_labels(), "grid": grid_cases(), "grid_boundaries": additive_and_ties(),
            "rank_counter": counter_cases(), "all_distinct_groups": all_distinct_groups(),
            "chronological": online_cases(), "sampled_issuer": sampled_cases()}


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2))
