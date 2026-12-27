"""Independent exact replay of section 1 of Sufficient Work PR #22 comment 8111394490.

Source: https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8111394490
Uses the construction printed in the comment. Run with Python 3.11 and assertions.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt


N = 64
IDS = tuple(range(1, N + 1))
SELECTED = frozenset(range(1, 17))
FULL = (SELECTED - {16}) | {17}
RADIUS = 10**12
DELTA = Q(1, 10**6)
EPSILON = Q(1, 100)
AMPLITUDE = 100
X_GAP = Q(2, 10**8)
REMAINDER = Q(15, 10**6)


def coefficient(winners, i):
    return (i in winners) - Q(1, 4)


@dataclass(frozen=True)
class Row:
    x_squared: Q
    y: Q
    z: Q
    signed_amplitude: Q
    a: Q

    def head_score_squared(self):
        return self.y**2 / (self.x_squared + self.y**2)

    def full_score_numerator(self):
        return self.y + self.z


def make_row(i):
    y = Q(65 - i, 10**9)
    z = DELTA if i in FULL else 0
    b = 1 / (4 * coefficient(SELECTED, i))
    a = 0
    if i <= 15:
        a = (AMPLITUDE + 4 * EPSILON) / 45
    elif i == 17:
        a = AMPLITUDE
    x_squared = RADIUS**2 - y**2 - z**2 - b**2 - a**2
    assert (RADIUS - X_GAP)**2 < x_squared < RADIUS**2
    for sign in (-1, 1):
        assert x_squared + y**2 + z**2 + (sign * b)**2 + a**2 == RADIUS**2
    return Row(x_squared, y, z, b, a)


def check_public_data(rows):
    head_scores = [rows[i].head_score_squared() for i in IDS]
    assert all(score > 0 for score in head_scores)
    assert all(a > b for a, b in zip(head_scores, head_scores[1:]))
    full_scores = {i: rows[i].full_score_numerator() for i in IDS}
    assert len(set(full_scores.values())) == N
    full_order = sorted(IDS, key=full_scores.get, reverse=True)
    assert full_order == list(range(1, 16)) + [17, 16] + list(range(18, 65))
    assert set(full_order[:16]) == FULL and len(FULL & SELECTED) == 15
    inversions = sum(full_scores[i] < full_scores[j] for i, j in combinations(IDS, 2))
    assert inversions == 1
    assert 1 - Q(2 * inversions, comb(N, 2)) == Q(1007, 1008)


def centered_coordinates(rows, winners):
    coeff = {i: coefficient(winners, i) for i in IDS}
    assert sum(coeff.values()) == 0
    variation = sum(map(abs, coeff.values()))
    assert variation == 24
    # In the first coordinate center x_i - R instead of x_i.
    x_bound = variation * X_GAP
    y = sum(coeff[i] * rows[i].y for i in IDS)
    z = sum(coeff[i] * rows[i].z for i in IDS)
    assert x_bound**2 + y**2 + z**2 < REMAINDER**2
    signed = {i: coeff[i] * rows[i].signed_amplitude for i in IDS}
    a = sum(coeff[i] * rows[i].a for i in IDS)
    return z, signed, a


def sqrt_floor_units(x, units):
    scaled = x * units**2
    return isqrt(scaled.numerator // scaled.denominator)


def check_angles(rows):
    z_s, signed_s, a_s = centered_coordinates(rows, SELECTED)
    z_f, signed_f, a_f = centered_coordinates(rows, FULL)
    assert (z_s, z_f) == (11 * DELTA, 12 * DELTA)
    assert (a_s, a_f) == (EPSILON, AMPLITUDE + EPSILON)
    # Coefficient identities prove the sign sums for *every* assignment.
    assert all(signed_s[i] == Q(1, 4) for i in IDS)
    correction = {i: signed_f[i] - signed_s[i] for i in IDS if signed_s[i] != signed_f[i]}
    assert correction == {16: -Q(1, 3), 17: -1}
    assert a_s > 0 and a_f > 0  # Both directions exist on the whole sign cube.

    good_squared, adverse_squared = [], []
    for k in (31, 32, 33):
        layer_size = 0
        for sign16, sign17 in product((-1, 1), repeat=2):
            positives_fixed = (sign16 > 0) + (sign17 > 0)
            layer_size += comb(62, k - positives_fixed)
            r = Q(2 * k - 64, 4)
            t = r + correction[16] * sign16 + correction[17] * sign17
            principal_dot = r * t + a_s * a_f
            s_squared = r**2 + a_s**2
            f_squared = t**2 + a_f**2
            if k == 32:
                # Cauchy-Schwarz on the first three coordinates; signed numerator is positive.
                dot_lower = principal_dot - REMAINDER**2
                assert dot_lower > 0
                squared = dot_lower**2 / ((s_squared + REMAINDER**2) * (f_squared + REMAINDER**2))
                assert squared > Q(999, 1000)**2
                good_squared.append(squared)
            else:
                dot_upper = abs(principal_dot) + REMAINDER**2
                squared = dot_upper**2 / (s_squared * f_squared)
                assert squared < Q(1, 25)**2
                adverse_squared.append(squared)
        assert layer_size == comb(N, k)
    assert len(good_squared) == 4 and len(adverse_squared) == 8
    units = 10**6
    low = sqrt_floor_units(min(good_squared), units)
    high = sqrt_floor_units(max(adverse_squared), units) + 1
    print(f"Squared rational enclosures over 12 classes give balanced cosine > {low}/{units}")
    print(f"and adjacent absolute cosine < {high}/{units}.")


def bit(word, i):
    return (word >> i) & 1


def padded_trace(word, n, request_ids, decision):
    seen = set(request_ids)
    assert len(seen) < n
    requests = list(request_ids)
    for i in range(n):
        if len(seen) == n - 1:
            break
        if i not in seen:
            requests.append(i)
            seen.add(i)
    missing, = set(range(n)) - seen
    return decision, tuple((i, bit(word, i)) for i in requests), missing


def check_injection(paths, n, eligible):
    images = set()
    for word, (decision, trace, missing) in enumerate(paths):
        if word.bit_count() != n // 2 or not eligible(decision):
            continue
        other = word ^ (1 << missing)
        assert abs(other.bit_count() - n // 2) == 1
        assert paths[other] == (decision, trace, missing)
        assert other not in images
        images.add(other)
    return len(images)


def check_all_four_id_trees():
    n = 4
    ids = tuple(range(n))
    schedules = decisions = 0
    for first in ids:
        remaining = tuple(i for i in ids if i != first)
        for second in product(remaining, repeat=2):
            # Prefix indices are 2*first_reply + second_reply.
            choices = [tuple(i for i in remaining if i != second[k // 2]) for k in range(4)]
            for third in product(*choices):
                paths = []
                for word in range(1 << n):
                    u = bit(word, first)
                    j = second[u]
                    prefix = 2 * u + bit(word, j)
                    k = third[prefix]
                    leaf = 2 * prefix + bit(word, k)
                    paths.append(padded_trace(word, n, [first, j, k], leaf))
                # Using the leaf as the decision tests its transcript before any labeling.
                assert check_injection(paths, n, lambda leaf: True) == comb(4, 2)
                good = Counter(path[0] for w, path in enumerate(paths) if w.bit_count() == 2)
                adverse = Counter(path[0] for w, path in enumerate(paths) if w.bit_count() in (1, 3))
                for mask in range(256):
                    accepting = [leaf for leaf in range(8) if bit(mask, leaf)]
                    assert sum(good[leaf] for leaf in accepting) <= sum(adverse[leaf] for leaf in accepting)
                    decisions += 1
                schedules += 1
    assert (schedules, decisions) == (576, 147456)
    print(f"Four-row exhaustive check: {schedules} adaptive schedules, {decisions} labeled rules.")


def check_early_repetition():
    # This rule may stop after one probe or ask twice about its second ID.
    for n in (4, 6, 8):
        paths = []
        for word in range(1 << n):
            if bit(word, 1):
                ids, approve = [1], True
            else:
                last = n - 1 if bit(word, 0) else 2
                ids, approve = [1, 0, 0, last], bit(word, last) == 0
            paths.append(padded_trace(word, n, ids, approve))
        injected = check_injection(paths, n, bool)
        assert 0 < injected < comb(n, n // 2)
    print("Canonical padding with early decisions and repeated IDs passed on 4, 6, and 8 rows.")


def check_risk_bound():
    good = comb(64, 32)
    adjacent = comb(64, 31) + comb(64, 33)
    assert Q(adjacent, good) == Q(64, 33)
    coverage_limit = Q(adjacent, good) / 20
    assert coverage_limit == Q(16, 165) < Q(1, 10)
    # Sharpness for the sign layers alone: omit a uniform ID, allow read weights 31 or
    # 32 and then accept with probability coverage_limit. No global claim at equality.
    for k in range(65):
        pass_omit = Q(k, 64) * (k - 1 in (31, 32)) + Q(64 - k, 64) * (k in (31, 32))
        actual = coverage_limit * pass_omit
        expected = {31: Q(1, 20), 32: coverage_limit, 33: Q(1, 20)}.get(k, 0)
        assert actual == expected
    print(f"At 63 probes mean balanced approval <= {coverage_limit} < 1/10.")
    print("The counting constant is attained on these sign layers.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to execute the arithmetic checks.")
    panel = {i: make_row(i) for i in IDS}
    check_public_data(panel)
    print("64 equal lengths, strict ranks, one inversion, 15 hits, Kendall 1007/1008.")
    check_angles(panel)
    check_all_four_id_trees()
    check_early_repetition()
    check_risk_bound()
