#!/usr/bin/env python3
"""Replay the exact gradient-observation examples using the standard library."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


def dot(left, right):
    return sum((a * b for a, b in zip(left, right, strict=True)), F(0))


def norm_sq(vector):
    return dot(vector, vector)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right, strict=True))


def scale(factor, vector):
    return tuple(factor * value for value in vector)


def gram(vectors):
    return tuple(tuple(dot(a, b) for b in vectors) for a in vectors)


def matvec(rows, vector):
    return tuple(dot(row, vector) for row in rows)


def lift(columns, vector):
    return matvec(tuple(zip(*columns, strict=True)), vector)


def outer_flat(cotangent, activation):
    return tuple(a * b for a in cotangent for b in activation)


def rational_sqrt(value):
    value = F(value)
    numerator = isqrt(value.numerator)
    denominator = isqrt(value.denominator)
    assert numerator**2 == value.numerator and denominator**2 == value.denominator
    return F(numerator, denominator)


def angular_area(rho, eta):
    return rational_sqrt((1 - rho**2) * (1 - eta**2))


def pair_penalty_sq(rho, eta, first, second):
    bracket = rho * eta - angular_area(rho, eta)
    return first**2 + second**2 - 2 * first * second * bracket


def worst_pair_cosine(eta, interval):
    lo, hi = interval
    return min(hi, max(lo, -eta))


def coefficient_matrix(u, w, v, t, first, second):
    return tuple(
        tuple(first * vi * uj - second * ti * wj for uj, wj in zip(u, w, strict=True))
        for vi, ti in zip(v, t, strict=True)
    )


def squared_orientation_maxima(matrix):
    # Parametrize each component of O(2) by one unit circle.
    # The two squared maxima use the rotation and reflection coefficients.
    (a, b), (c, d) = matrix
    return (a + d) ** 2 + (c - b) ** 2, (a - d) ** 2 + (b + c) ** 2


def same_subspace_opposite_embeddings():
    first_embedding, second_embedding = (0, 1), (0, -1)
    first_visible, second_visible = (1, 0), (-1, 0)
    direction = (1, 2)
    visible_gap = dot(first_visible, direction) - dot(second_visible, direction)
    first_pullback = dot(first_embedding, direction)
    second_pullback = dot(second_embedding, direction)
    normalizer_squared = norm_sq(direction) * 2
    assert normalizer_squared == 10
    assert second_embedding == scale(-1, first_embedding)
    assert pair_penalty_sq(1, -1, abs(first_pullback), abs(second_pullback)) == 16
    assert pair_penalty_sq(1, 1, abs(first_pullback), abs(second_pullback)) == 0
    gaps = []
    for latent_sign in (-1, 1):
        first = add(first_visible, scale(latent_sign, first_embedding))
        second = add(second_visible, scale(latent_sign, second_embedding))
        assert norm_sq(first) == norm_sq(second) == 2
        gaps.append(dot(first, direction) - dot(second, direction))
    assert gaps == [visible_gap - 4, visible_gap + 4] == [-2, 6]
    print("Same subspace with opposite embeddings: exact gap extrema -2/sqrt(10) and 6/sqrt(10).")


def distinct_supports():
    first_frame = ((1, 0, 0, 0), (0, 1, 0, 0))
    second_frame = ((0, 0, 1, 0), (0, F(3, 5), 0, F(4, 5)))
    identity = ((1, 0), (0, 1))
    assert gram(first_frame) == gram(second_frame) == identity
    assert first_frame != second_frame and dot(first_frame[1], second_frame[1]) != 0

    body_direction = (1, 0, F(3, 5), 1)
    head_direction = F(7, 6)
    u, w = (1, 0), (F(3, 5), F(4, 5))
    v = matvec(first_frame, body_direction)
    t = matvec(second_frame, body_direction)
    assert (v, t) == (u, w)
    assert dot(u, w) == dot(v, t) == F(3, 5)

    # Head length 3 and unread radius 4 give exact candidate normalizer 5.
    weight = F(4, 5)
    coeff = coefficient_matrix(u, w, v, t, weight, weight)
    rotation_squared, reflection_squared = squared_orientation_maxima(coeff)
    assert rotation_squared == 0
    assert reflection_squared == pair_penalty_sq(dot(u, w), dot(v, t), weight, weight)
    assert reflection_squared == F(32, 25) ** 2
    reflection = ((F(4, 5), -F(3, 5)), (-F(3, 5), -F(4, 5)))
    assert gram(reflection) == identity
    assert reflection[0][0] * reflection[1][1] - reflection[0][1] * reflection[1][0] == -1
    assert gram((matvec(reflection, u), matvec(reflection, w))) == gram((u, w))

    first_at_identity = lift(first_frame, u)
    second_at_identity = lift(second_frame, w)
    first_at_reflection = lift(first_frame, matvec(reflection, u))
    second_at_reflection = lift(second_frame, matvec(reflection, w))
    assert dot(first_at_identity, second_at_identity) == 0
    assert dot(first_at_reflection, second_at_reflection) == F(9, 25)
    reached = weight * (
        dot(first_at_reflection, body_direction) - dot(second_at_reflection, body_direction)
    )
    assert reached == F(32, 25)

    visible_gap = 2 * F(3, 5) * head_direction
    assert visible_gap == F(7, 5)
    assert visible_gap - reached == F(3, 25)
    assert visible_gap - 2 * weight == -F(1, 5)
    # Under separate-Gram observations at the identity, the candidate
    # residuals are orthogonal unit directions with radius 4. The squared
    # earlier residual penalty is larger than the squared visible gap.
    gram_only_squared = dot(body_direction, body_direction) * weight**2 * 2
    assert gram_only_squared == F(16 * 118, 625) > visible_gap**2
    # On the whole radial box [1,4]^2, the normalized unread weights
    # increase with radius, and the formula's bracket is negative.
    bracket = F(3, 5)**2 - F(4, 5)**2
    assert bracket == -F(7, 25)
    # The visible gap simultaneously decreases to its value at both caps.
    print("Distinct frames: 32/25 correction, 3/25 robust minimum gap")
    print("Both caps attain the minimum on [1,4]^2")
    print("Independent rows: -1/5 lower gap")
    print("Separate Grams: (35 - 4 sqrt(118))/25 lower gap")
    print("Rotations give zero correction. A reflection attains the full endpoint.")
    print("Ambient pair cosine 0 and 9/25 at the same latent cosine 3/5")


def unit_circle(parameter):
    denominator = 1 + parameter**2
    return (1 - parameter**2) / denominator, 2 * parameter / denominator


def orientation_regression():
    vectors = {(-1, 0)}
    vectors.update(unit_circle(F(i, j)) for i in range(-4, 5) for j in range(1, 5))
    e1 = (1, 0)
    weights = ((0, 0), (0, 1), (1, 0), (F(4, 5), F(3, 5)), (F(4, 5), F(4, 5)))
    for w, t, (first, second) in product(vectors, vectors, weights):
        coeff = coefficient_matrix(e1, w, e1, t, first, second)
        predicted = pair_penalty_sq(dot(e1, w), dot(e1, t), first, second)
        assert predicted == max(squared_orientation_maxima(coeff))
    cases = len(vectors) ** 2 * len(weights)
    assert cases == 2880
    print(f"Orientation identity passed {cases} exact cases.")

    target = (F(3, 5), F(4, 5))
    first, second = F(4, 5), F(3, 5)
    interval_cases = (
        (F(3, 5), F(4, 5), F(3, 5)),
        (-1, -F(4, 5), -F(4, 5)),
        (-F(4, 5), F(3, 5), -F(3, 5)),
        (-F(3, 5), -F(3, 5), -F(3, 5)),
        (-1, 1, -F(3, 5)),
        (1, 1, 1),
        (-1, -1, -1),
    )
    for lo, hi, expected in interval_cases:
        assert worst_pair_cosine(dot(e1, target), (lo, hi)) == expected
        witness = (expected, rational_sqrt(1 - expected**2))
        witness_coeff = coefficient_matrix(e1, witness, e1, target, first, second)
        witness_score = max(squared_orientation_maxima(witness_coeff))
        for w in vectors:
            if lo <= w[0] <= hi:
                coeff = coefficient_matrix(e1, w, e1, target, first, second)
                assert witness_score >= max(squared_orientation_maxima(coeff))
    print(f"Angle clamp: {len(interval_cases)} exact interval fixtures")

    # O(1) has only two elements. The interval excludes rho=-1.
    possible_rhos = [rho for rho in (-1, 1) if -F(1, 2) <= rho <= 1]
    assert possible_rhos == [1]
    exact_corrections = [
        abs(sign * (first - first * rho))
        for sign, rho in product((-1, 1), possible_rhos)
    ]
    assert max(exact_corrections) == 0
    impossible_clamp = 2 * first**2 - 2 * first**2 * (-F(1, 2))
    assert impossible_clamp == F(48, 25)
    print("Dimension one: applying continuous clamp would give an infeasible answer")


def strict_two_row_affine():
    # A bias-free unread linear block is the affine special case used here.
    # Validation direction consists of one visible coordinate and I_2.
    a1, a2 = (F(1), F(0)), (F(4, 5), F(3, 5))
    e1, e2 = (1, 0), (0, 1)
    m_head = F(19, 20)
    m_body = (1, 0, 0, 1)
    identity = ((1, 0), (0, 1))
    assert dot(a1, a1) == dot(a2, a2) == 1
    assert dot(m_body, m_body) == 2
    eta = dot(a1, a2)
    assert eta == F(4, 5)
    assert 1 - eta**2 == F(3, 5)**2

    # For any unread radii r_i in [0,1], f_i=r_i/sqrt(1+r_i^2) is at
    # most 1/sqrt(2), and the visible gap is at least (19/10)/sqrt(2).
    # The measured raw cotangent dot is zero. When both radii are
    # positive, rho=0 and the squared coupled penalty is
    # f_1^2 + f_2^2 + (6/5) f_1 f_2. The same formula covers zero weights.
    scaled_visible_gap = 2 * m_head
    scaled_residual_penalty_squared = 2 + 2 * F(3, 5)
    assert scaled_visible_gap == F(19, 10)
    assert scaled_residual_penalty_squared == F(16, 5)
    assert scaled_visible_gap**2 > scaled_residual_penalty_squared

    # At both caps, the unit cotangents below attain the sharp lower
    # gap. Denominator sqrt(5) is factored out of both vectors.
    extremizer_1, extremizer_2 = (-2, 1), (1, 2)
    assert gram((extremizer_1, extremizer_2)) == ((5, 0), (0, 5))
    projected_difference = dot(extremizer_1, a1) - dot(extremizer_2, a2)
    assert projected_difference == -4
    assert projected_difference**2 / F(5) == scaled_residual_penalty_squared

    # Independent row observations keep inputs and exact radii fixed.
    independent_1, independent_2 = (-1, 0), a2
    assert dot(independent_1, independent_1) == dot(independent_2, independent_2) == 1
    assert m_head * 2 + dot(independent_1, a1) - dot(independent_2, a2) == -F(1, 10)

    # Separate-Gram observations keep the full named validation direction
    # fixed, but do not see the row-specific affine input support. The
    # reference and alternative share their separate candidate Gram.
    reference = (outer_flat(e1, a1), outer_flat(e2, a2))
    gram_only = (outer_flat((-1, 0), e1), outer_flat(e2, e2))
    assert gram(reference) == gram(gram_only) == identity
    assert scaled_visible_gap + dot(reference[0], m_body) - dot(reference[1], m_body) > 0
    assert scaled_visible_gap + dot(gram_only[0], m_body) - dot(gram_only[1], m_body) == -F(1, 10)
    print("Strict affine pair: exact coupled gap (19/10 - 4/sqrt(5))/sqrt(2) > 0")
    print("Both separate-Gram and independent alternatives have gap -1/(10 sqrt(2))")
    print("Gaps omit the common validation normalizer")


def forest_cutoff():
    # Coordinates are head, body anchor, and an unread plane.
    visible = ((1, 1, 0, 0), (-1, -1, 0, 0), (-4, -4, 0, 0))
    residual = ((0, 0, F(3, 5), F(4, 5)),
                (0, 0, -F(3, 5), F(4, 5)),
                (0, 0, 0, 1))
    validation = (F(1, 4), F(1, 2), 0, 1)
    gradients = tuple(add(p, z) for p, z in zip(visible, residual, strict=True))
    lengths_squared = tuple(dot(g, g) for g in gradients)
    assert lengths_squared == (3, 3, 33)
    assert dot(validation, validation) == F(21, 16)
    assert validation[0] * gradients[0][0] > max(
        validation[0] * candidate[0] for candidate in gradients[1:]
    )
    edge_13, edge_23 = dot(residual[0], residual[2]), dot(residual[1], residual[2])
    assert edge_13 == edge_23 == F(4, 5)
    assert all(dot(z, z) == 1 for z in residual)

    # Project onto row 3's unread direction. For all admissible norms,
    # the projected product is >= 16/25 and the orthogonal product >= -9/25.
    pair_lower = edge_13 * edge_23 - (1 - edge_13**2)
    assert pair_lower == F(7, 25) == dot(residual[0], residual[1])
    visible_gap = dot(visible[0], validation) - dot(visible[1], validation)
    assert visible_gap == F(3, 2)
    # Candidate denominators <= sqrt(3), and each squared normalized unread
    # radius <= 1/3. Thus the lower gap is (3/2 - 6/5)/sqrt(3).
    assert 2 - 2 * pair_lower == F(6, 5)**2
    lower_gap = visible_gap - F(6, 5)
    assert lower_gap == F(3, 10)
    worst_validation = (F(1, 4), F(1, 2), -1, 0)
    assert dot(worst_validation, worst_validation) == dot(validation, validation)
    assert dot(gradients[0], worst_validation) - dot(gradients[1], worst_validation) == lower_gap

    # Row 3 upper <= -2/sqrt(33), row 1 lower >= -1/(4 sqrt(3)).
    assert dot(visible[2], validation) + 1 == -2
    assert dot(visible[0], validation) - 1 == -F(1, 4)
    assert F(4, 33) > F(1, 48)

    # The lower and upper endpoint completions of residual Gram entry (1,2)
    # preserve observed edges and every radius, so that entry is unmeasured.
    another_residual = (residual[0], residual[0], residual[2])
    assert dot(another_residual[0], another_residual[1]) == 1
    assert [dot(z, another_residual[2]) for z in another_residual[:2]] == [
        edge_13, edge_23
    ]

    # With separate full Grams only, reflecting candidate anchors preserves
    # every observed Gram entry and the actual validation gradient.
    gram_only = tuple((g[0], -g[1], g[2], g[3]) for g in gradients)
    assert gram(gram_only) == gram(gradients)
    assert tuple(g[0] for g in gram_only) == tuple(g[0] for g in gradients)
    reference_scores = tuple(dot(g, validation) for g in gradients)
    gram_only_scores = tuple(dot(g, validation) for g in gram_only)
    assert reference_scores[0] - reference_scores[1] == F(3, 2)
    assert gram_only_scores[0] - gram_only_scores[1] == -F(1, 2)
    assert gram_only_scores[1] > 0 and gram_only_scores[2] > 0
    assert gram_only_scores[1]**2 / lengths_squared[1] > (
        gram_only_scores[2]**2 / lengths_squared[2]
    )

    # With rowwise observations only, preserve the full validation direction
    # and even every candidate norm, while reversing rows 1 and 2.
    independent = (add(visible[0], (0, 0, 0, -1)),
                   add(visible[1], (0, 0, 0, 1)),
                   gradients[2])
    assert tuple(dot(g, g) for g in independent) == lengths_squared
    assert tuple(dot(g, validation) for g in independent) == (-F(1, 4), F(1, 4), -2)
    print("Three-row forest with variable radii capped at one")
    print(f"  Only edge dots 13 and 23 read: {edge_13}, {edge_23}")
    print(f"  Sharp lower residual pair entry 12: {pair_lower}")
    print(f"  Sharp robust minimum gap to row 2: {lower_gap}/sqrt(3)")
    print("  Separate-Gram-only and independent-row-only: -1/(2 sqrt(3))")
    print("  Gaps omit the common positive validation normalizer")


def dimension_boundary():
    # Fixed path of three right angles. In the plane, O(2) forces either sign
    # at every step. Endpoints are orthogonal for every signed realization.
    def turn(vector, sign):
        x, y = vector
        return -sign * y, sign * x

    for signs in product((-1, 1), repeat=3):
        root = (1, 0)
        chain = [root]
        for sign in signs:
            chain.append(turn(chain[-1], sign))
        assert all(dot(a, b) == 0 for a, b in zip(chain[:-1], chain[1:], strict=True))
        assert dot(root, chain[-1]) == 0

    # Three dimensions admit both extreme endpoints and all intermediate
    # ones, by varying the last unit vector in the first two coordinates.
    root, u, v = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    for endpoint in (root, (-1, 0, 0), (F(3, 5), F(4, 5), 0)):
        assert dot(endpoint, endpoint) == 1
        assert dot(root, u) == dot(u, v) == dot(v, endpoint) == 0
    print("Three right-angle edges: endpoint cosine 0 in d=2, [-1,1] in d>=3")


def affine_gradient(visible, x, cotangent):
    # f_{w,H}(p,x,b) = w·p + b^T H (x,1), with all parameters zero
    # and squared loss (f+1)^2/2. The flat list includes both trainable blocks.
    return visible + outer_flat(cotangent, (x, 1))


def mean_gradient(rows):
    return tuple(sum(F(value, len(rows)) for value in column)
                 for column in zip(*rows, strict=True))


def interval_step(old, edge):
    # Enclose the cosine of the new endpoint angle via an exact spherical
    # triangle step. In dimension two the whole interval may be a relaxation.
    a, b = old
    c, d = edge

    if a + c > 0:
        lo = a * c - angular_area(a, c)
    elif b + d < 0:
        lo = b * d - angular_area(b, d)
    else:
        lo = F(-1)
    if b < c:
        hi = b * c + angular_area(b, c)
    elif d < a:
        hi = a * d + angular_area(d, a)
    else:
        hi = F(1)
    return lo, hi


def forest_interval(start, finish, observations):
    stack = [(start, (start,), (F(1), F(1)))]
    while stack:
        current, visited, interval = stack.pop()
        if current == finish:
            return interval
        for (one, other), rho in observations.items():
            if other == current:
                one, other = other, one
            if one == current and other not in visited:
                next_interval = interval_step(interval, (rho, rho))
                stack.append((other, (*visited, other), next_interval))
    raise AssertionError("endpoints must be connected by the declared tree")


def affine_control():
    # Fixed row table. Each row gives unit head feature, scalar body input,
    # and unit body cotangent. The observation model exposes the first two
    # fields (with head feature scaled to length 3), candidate radii 4, and
    # the chosen dot products of unit cotangents.
    rows = (
        ((F(1), F(0)), F(0), (F(0), F(1))),
        ((F(24, 25), F(7, 25)), F(7, 24), (F(60, 901), F(899, 901))),
        ((F(4, 5), F(3, 5)), F(7, 24), (F(0), F(1))),
        ((F(3, 5), F(4, 5)), F(3, 4), (F(0), F(1))),
        ((F(0), F(1)), -F(3, 4), (F(3, 5), F(4, 5))),
        ((-F(3, 5), F(4, 5)), F(4, 3), (F(4, 5), F(3, 5))),
        ((-F(1), F(0)), -F(7, 24), (F(0), -F(1))),
    )
    selected = (0, 1)
    comparison = tuple(product(selected, range(2, len(rows))))
    head = [scale(3, p) for p, _, _ in rows]
    inputs = [(x, F(1)) for _, x, _ in rows]
    directions = [u for _, _, u in rows]
    a_norms = [rational_sqrt(norm_sq(a)) for a in inputs]
    unit_inputs = [scale(1 / length, a) for a, length in zip(inputs, a_norms, strict=True)]
    assert all(norm_sq(u) == 1 for u in (*directions, *unit_inputs))

    validation_rows = ((1, (1, 1)), (-1, (-1, 1)))
    validation = tuple(affine_gradient((2, 0), x, u) for x, u in validation_rows)
    mean = mean_gradient(validation)
    assert mean == (2, 0, 1, 0, 0, 1)
    assert norm_sq(mean) == 6

    def candidate_gradients(cotangent_directions):
        features = zip(head, inputs, a_norms, cotangent_directions, strict=True)
        return [affine_gradient(p, a[0], scale(4 / length, u))
                for p, a, length, u in features]

    gradients = candidate_gradients(directions)
    assert all(norm_sq(g) == 25 for g in gradients)
    visible_scores = [dot(mean[:2], p) / 5 for p in head]
    exact_scores = [dot(mean, g) / 5 for g in gradients]
    factored_scores = [
        visible + F(4, 5) * dot(a, u)
        for visible, a, u in zip(visible_scores, unit_inputs, directions, strict=True)
    ]
    assert exact_scores == factored_scores
    assert tuple(sorted(range(len(rows)), key=lambda i: -visible_scores[i])[:2]) == selected
    assert tuple(sorted(range(len(rows)), key=lambda i: -exact_scores[i])[:2]) == selected

    rowwise = set()
    direct = set()
    measured_pairs = {}
    radius_weight = F(4, 5)
    for i, j in comparison:
        visible_gap = visible_scores[i] - visible_scores[j]
        actual_gap = exact_scores[i] - exact_scores[j]
        assert actual_gap > 0 and visible_gap > 0
        if visible_gap > 2 * radius_weight:
            rowwise.add((i, j))
            continue
        # A hypothetical independent-row completion realizes the unfavorable
        # signs while preserving radii and visible pieces.
        assert visible_gap < 2 * radius_weight
        rho = dot(directions[i], directions[j])
        measured_pairs[i, j] = rho
        eta = dot(unit_inputs[i], unit_inputs[j])
        penalty_sq = pair_penalty_sq(rho, eta, radius_weight, radius_weight)
        assert (actual_gap - visible_gap)**2 <= penalty_sq
        if visible_gap**2 > penalty_sq:
            direct.add((i, j))

    # A fixed four-edge forest on the five rows reaching the independent
    # ambiguity check. Its edges are declared separately from the direct test.
    edge_mask = ((0, 2), (0, 3), (2, 1), (1, 4))
    forest_observations = {(i, j): dot(directions[i], directions[j]) for i, j in edge_mask}
    forest = set()
    for i, j in measured_pairs:
        lo, hi = forest_interval(i, j, forest_observations)
        assert lo <= measured_pairs[i, j] <= hi
        eta = dot(unit_inputs[i], unit_inputs[j])
        rho = worst_pair_cosine(eta, (lo, hi))
        penalty_sq = pair_penalty_sq(rho, eta, radius_weight, radius_weight)
        if (visible_scores[i] - visible_scores[j])**2 > penalty_sq:
            forest.add((i, j))

    assert len(comparison) == 10 and len(rowwise) == 4
    assert len(measured_pairs) == 6 and len(direct) == len(forest) == 5
    assert direct == forest and set(comparison) - rowwise - direct == {(0, 3)}

    # The unresolved (1,4) pair is genuinely ambiguous even with every
    # latent dot. A common rational rotation preserves the whole latent Gram.
    rotation = ((-F(7, 25), F(24, 25)), (-F(24, 25), -F(7, 25)))
    rotated = [tuple(dot(row, u) for row in rotation) for u in directions]
    assert all(dot(rotated[i], rotated[j]) == dot(directions[i], directions[j])
               for i, j in product(range(len(rows)), repeat=2))
    alternative = candidate_gradients(rotated)
    assert all(norm_sq(g) == 25 for g in alternative)
    reverse_gap = (dot(mean, alternative[0]) - dot(mean, alternative[3])) / 5
    assert reverse_gap == -F(16, 625)

    print("Seven affine-model candidates, two validation rows, head top-2")
    print("Candidate residual radii 4, full normalizers 5, validation norm sqrt(6)")
    print("Projected separate information: 4/10 strict cross-cutoff gaps")
    print("Six direct latent dots on the ambiguous pairs: 9/10")
    print("Four fixed forest dots on five vertices: 9/10")
    print("Reference direct cosines: all 10 gaps positive")
    print("Compatible rotated completion: row 1 vs. row 4 gap -16/(625 sqrt(6))")


def edge_dots(vectors, edges):
    return tuple(dot(vectors[i], vectors[j]) for i, j in edges)


def nonnegative_threshold_witness():
    # The forest is i--middle--j with an extra branch at middle. The cap
    # completion preserves the three observed dots and the missing (i,j) dot.
    left = (F(4, 5), F(0), F(0))
    right = (F(0), F(8, 5), F(0))
    middle = (F(15, 52), F(5, 13), F(0))
    branch = (F(0), F(0), F(1, 2))
    initial = (left, right, middle, branch)
    inflated = ((F(1), F(0), F(0)), (F(0), F(2), F(0)),
                (F(3, 13), F(4, 13), F(12, 13)),
                (F(4, 5), -F(3, 5), F(0)))
    forest = ((0, 2), (1, 2), (2, 3))
    edges = (*forest, (0, 1))
    assert edge_dots(initial, edges) == edge_dots(inflated, edges) == (
        F(3, 13), F(8, 13), 0, 0
    )
    caps_squared = (1, 9, 1, 1)
    assert all(norm_sq(x) < cap for x, cap in zip(initial, caps_squared, strict=True))
    assert tuple(norm_sq(x) for x in inflated) == (1, 4, 1, 1)
    h_left, h_right = F(3, 5), F(6, 5)
    for vectors in (initial, inflated):
        d_left_squared = h_left**2 + norm_sq(vectors[0])
        d_right_squared = h_right**2 + norm_sq(vectors[1])
        assert d_right_squared == 4 * d_left_squared

    # Visible direction 3/2, opposite visible rows, and residual pullbacks
    # -e_1 and e_2 give an unnormalized direction gap in units of 1/d_left.
    def scaled_gap(vectors):
        first = h_left * F(3, 2) - vectors[0][0]
        second = -h_right * F(3, 2) + vectors[1][1]
        return first - second / 2

    assert h_left**2 + norm_sq(left) == 1
    assert scaled_gap(initial) == F(1, 5)
    assert scaled_gap(inflated) == -F(1, 5)
    print("Dimension 3: nonnegative threshold 1/5 has a cap obstruction")
    print("  Path and branch products fixed, normalizer ratio 2 preserved")
    print("  Both nonendpoints and exactly one endpoint at cap")


def planar_counterexample():
    # Unit-cap leaves tied by raw dot 1 force both endpoints to radius 1.
    v_left, v_right = (F(1), F(0)), (-F(7, 25), F(24, 25))
    left, right, middle = (-F(1), F(0)), v_right, (-F(3, 5), F(9, 20))
    vectors = (left, right, middle, left, right)
    forest = ((0, 2), (1, 2), (0, 3), (1, 4))
    assert edge_dots(vectors, forest) == (F(3, 5), F(3, 5), 1, 1)
    assert tuple(norm_sq(x) for x in vectors) == (1, 1, F(9, 16), 1, 1)
    assert dot(left, right) == F(7, 25) == -dot(v_left, v_right)
    normalizer = F(5, 4)
    h = F(3, 4)
    validation_head = F(13, 10)
    visible_gap = 2 * h * validation_head / normalizer
    assert normalizer**2 == h**2 + 1
    assert visible_gap == F(39, 25)
    assert norm_sq(v_left) == norm_sq(v_right) == 1
    # The two pullbacks can be obtained with the unread validation
    # block I_2 and unit affine inputs v_left and v_right.
    actual_gap = visible_gap + (dot(left, v_left) - dot(right, v_right)) / normalizer
    assert actual_gap == -F(1, 25)

    # Rotate the capped middle to (0,1). Each endpoint has second
    # coordinate 3/5 and first coordinate either -4/5 or 4/5.
    endpoints = ((-F(4, 5), F(3, 5)), (F(4, 5), F(3, 5)))
    cap_rhos = {dot(x, y) for x in endpoints for y in endpoints}
    assert cap_rhos == {1, -F(7, 25)}
    eta = dot(v_left, v_right)
    weight = 1 / normalizer
    cap_corrections = [
        rational_sqrt(pair_penalty_sq(rho, eta, weight, weight)) for rho in cap_rhos
    ]
    assert max(cap_corrections) == F(192, 125)
    assert visible_gap - max(cap_corrections) == F(3, 125)

    # A third latent dimension would allow adding an orthogonal component
    # of squared length 7/16 to the middle, preserving its two edge dots.
    assert norm_sq(middle) + F(7, 16) == 1
    print("Dimension 2: interior gap -1/25, all cap gaps >= 3/125")


def negative_threshold_counterexample():
    # Unit visible directions -e and e, validation visible e. Both
    # unread pullbacks equal the same unit vector. The single raw dot
    # equals -1 and the two radii have cap 2.
    threshold = -F(14, 5)
    left, right = (-1, 0, 0), (1, 0, 0)
    projected = (1, 0, 0)
    assert dot(left, right) == -1
    assert norm_sq(left) == norm_sq(right) == 1
    numerator = -1 + dot(left, projected) - (1 + dot(right, projected))
    assert numerator == -4
    # The interior gap is -4/sqrt(2). At either cap, its most
    # unfavorable magnitude is at most 3/sqrt(5) + sqrt(2).
    assert F(numerator**2, 2) > threshold**2
    assert F(9, 5) < F(27, 20)**2
    assert F(2) < F(10, 7)**2
    assert F(27, 20) + F(10, 7) < -threshold
    print("Negative threshold -14/5: interior obstruction, none at either cap")


def lifted_cap_certificate():
    # Two physical latent coordinates, the lift's anchor e, and an extra
    # Gram factor coordinate. The last alternative uses the extra direction.
    v_i = (1, 0, 0, 0)
    v_j = (F(24, 25), F(7, 25), 0, 0)
    e = (0, 0, 1, 0)
    s_1 = (-F(4, 5), F(3, 5), 0, 0)
    s_2 = (F(3, 5), F(4, 5), 0, 0)
    w_1 = scale(F(4, 5), s_1)
    w_2 = add(scale(F(4, 5), s_2), scale(F(3, 5), e))
    witness = (w_1, w_2)
    weight = ((F(4, 5), -F(3, 5)), (-F(3, 5), F(4, 5)))
    assert weight[0][0] > 0
    assert weight[0][0] * weight[1][1] - weight[0][1]**2 == F(7, 25)

    def weighted_dot(left, right):
        return sum(weight[a][b] * dot(left[a], right[b]) for a, b in product(range(2), repeat=2))

    alternatives = (
        witness,
        (scale(F(4, 5), v_i), e),
        (scale(F(4, 5), v_i), (0, F(3, 5), F(4, 5), 0)),
        (w_1, (0, 0, F(3, 5), F(4, 5))),
    )
    expected_gram = ((F(16, 25), 0), (0, 1))
    gaps = []
    for z in alternatives:
        z_1, z_2 = z
        assert gram(z) == expected_gram
        assert dot(z_1, e) == 0
        tau = dot(e, z_2) / 3
        assert F(1, 5) <= tau <= F(1, 3)
        gap = F(7, 2) * (F(1, 5) + tau) + dot(v_i, z_1) - dot(v_j, z_2)
        gaps.append(gap)

        cross = F(4, 5) * (dot(v_j, z_2) - dot(v_i, z_1)) + F(36, 25) * tau
        assert weighted_dot(z, witness) == cross
        assert weighted_dot(z, z) == weighted_dot(witness, witness)
        delta = (add(z_1, scale(-1, w_1)), add(z_2, scale(-1, w_2)))
        square_term = weighted_dot(delta, delta)
        assert square_term >= 0
        assert gap - F(3, 25) == F(5, 8) * square_term + F(53, 10) * (tau - F(1, 5))

        x_i = scale(5, z_1)
        x_j = scale(1 / tau, add(z_2, scale(-3 * tau, e)))
        assert dot(x_i, x_j) == 0
        assert norm_sq(x_i) == 16
        assert norm_sq(x_j) == 1 / tau**2 - 9 <= 16
        # The negated reflection interchanges the two physical directions
        # and preserves dot products including on the extra factor coordinate.
        rotation = ((-F(24, 25), -F(7, 25), 0, 0),
                    (-F(7, 25), F(24, 25), 0, 0),
                    (0, 0, 1, 0), (0, 0, 0, 1))
        swapped_i, swapped_j = matvec(rotation, x_j), matvec(rotation, x_i)
        swapped_gap = tau * (F(7, 2) + dot(v_i, swapped_i)) - (
            -F(7, 2) + dot(v_j, swapped_j)
        ) / 5
        assert gram((swapped_i, swapped_j)) == gram((x_j, x_i))
        assert swapped_gap == gap

    assert gaps[0] == F(3, 25) and all(gap > gaps[0] for gap in gaps[1:])
    validation_normalizer = rational_sqrt(F(7, 6)**2 + 2)
    assert validation_normalizer == F(11, 6)
    assert gaps[0] / validation_normalizer == F(18, 275)
    print("Lifted cap identity passed four feasible Grams.")
    print("Both cap faces attain the normalized gap 18/275.")


def coupled_norm_queries():
    direction = (F(3, 5), F(4, 5), 0)
    numerators = (F(8, 5), F(2, 5))
    norm_floor_sq = F(41, 16)
    raw_dot = F(25, 16)

    def inspect(t_1, t_2):
        residuals = ((0, F(5, 4), t_1), (0, F(5, 4), t_2))
        rows = (add((1, 0, 0), residuals[0]), add((-1, 0, 0), residuals[1]))
        assert norm_sq(direction) == 1
        assert tuple(dot(z, direction) for z in residuals) == (1, 1)
        assert tuple(dot(g, direction) for g in rows) == numerators
        lengths_sq = tuple(norm_sq(g) for g in rows)
        assert lengths_sq == (norm_floor_sq + t_1**2, norm_floor_sq + t_2**2)
        scores = tuple(signed_cosine_square(q, d_sq)
                       for q, d_sq in zip(numerators, lengths_sq, strict=True))
        assert dot(*residuals) == raw_dot + t_1 * t_2
        return lengths_sq, scores, dot(*residuals)

    assert signed_cosine_square(numerators[0], norm_floor_sq) > (
        signed_cosine_square(numerators[1], norm_floor_sq)
    )
    for t_1, t_2 in ((0, 0), (0, 4), (1, 0), (10, 0), (-10, 0)):
        lengths, scores, measured = inspect(t_1, t_2)
        assert measured == raw_dot
        observed_first = lengths[0]
        if observed_first == norm_floor_sq:
            assert scores[0] > scores[1]
        else:
            assert lengths[1] == norm_floor_sq
            assert scores[1] == signed_cosine_square(numerators[1], norm_floor_sq)

    floor_case, hard_case, independent_case = (
        inspect(*pair) for pair in ((0, 0), (10, 0), (10, 10))
    )
    assert floor_case[1][0] > floor_case[1][1]
    assert hard_case[1][1] > hard_case[1][0]
    assert independent_case[1][0] > independent_case[1][1]
    # If only row 2 is queried, the floor case is indistinguishable.
    # If only row 1 is queried, the independent alternative is indistinguishable.
    assert floor_case[0][1] == hard_case[0][1]
    assert independent_case[0][0] == hard_case[0][0]
    assert floor_case[2] == hard_case[2] == raw_dot < independent_case[2]
    print("The raw dot reduces worst-case norm queries on the fixture from two to one.")


ALIGNMENT_VISIBLE = ((2, 0, 1), (2, 1, 0), (-4, -1, -1))


def signed_cosine_square(numerator, squared_norm):
    return F(numerator * abs(numerator), squared_norm)


def signed_squared_score(x):
    return signed_cosine_square(x[0], norm_sq(x))


def centered_rows(rows):
    negative_mean = scale(-1, mean_gradient(rows))
    return tuple(add(g, negative_mean) for g in rows)


def observe_alignment(z_a, z_b, b_wins_ties=True):
    residuals = (z_a, z_b, (0, 0))
    gradients = tuple(p + z for p, z in zip(ALIGNMENT_VISIBLE, residuals, strict=True))
    priorities = (1, 0, 2) if b_wins_ties else (0, 1, 2)
    winner = max(range(3), key=lambda i: (signed_squared_score(gradients[i]), -priorities[i]))
    centered = centered_rows(gradients)
    centered_a, centered_b = centered[:2]
    x_squared, y_squared, s = norm_sq(z_a), norm_sq(z_b), dot(z_a, z_b)
    ab_dot = dot(centered_a, centered_b)
    a_squared, b_squared = norm_sq(centered_a), norm_sq(centered_b)
    assert ab_dot == 4 + F(-2 * x_squared - 2 * y_squared + 5 * s, 9)
    assert a_squared == 5 + F(4 * x_squared + y_squared - 4 * s, 9)
    assert b_squared == 5 + F(x_squared + 4 * y_squared - 4 * s, 9)
    assert winner == int(y_squared <= x_squared if b_wins_ties else y_squared < x_squared)
    return winner, ab_dot, a_squared, b_squared


def alignment_extrema():
    frozen_head = tuple(p[:2] for p in ALIGNMENT_VISIBLE)
    assert max(range(3), key=lambda i: signed_squared_score(frozen_head[i])) == 0
    a_wins = observe_alignment((0, 0), (1, 0))
    b_wins = observe_alignment((1, 0), (0, 0))
    assert a_wins[0] == 0 and b_wins[0] == 1

    unconditional = observe_alignment((1, 0), (-10, 0))
    assert unconditional[:2] == (0, -24)
    antiparallel = observe_alignment((1, 0), (-1, 0))
    assert antiparallel == (1, 3, 6, 6)
    orthogonal = observe_alignment((1, 0), (0, 1))
    assert orthogonal == (1, F(32, 9), F(50, 9), F(50, 9))
    assert F(antiparallel[1], antiparallel[2]) == F(1, 2)
    assert F(orthogonal[1], orthogonal[2]) == F(16, 25)

    assert observe_alignment((1, 0), (-1, 0), b_wins_ties=False)[0] == 0
    assert observe_alignment((1, 0), (0, 1), b_wins_ties=False)[0] == 0
    for j in (2, 5, 10, 100):
        t = 1 - F(1, j)
        for z_b in ((-t, 0), (0, t)):
            winner, total, norm_a, norm_b = observe_alignment((1, 0), z_b, b_wins_ties=False)
            assert winner == 1 and norm_a > 0 and norm_b > 0
            assert total > (3 if z_b[0] else F(32, 9))
            bound = F(1, 2) if z_b[0] else F(16, 25)
            assert total**2 > bound**2 * norm_a * norm_b

    # With one-dimensional unread space and s=0, y=0 whenever B wins.
    # The attained lower cosine is 34 / (7 sqrt(46)), by using x=1.
    assert b_wins == (1, F(34, 9), F(49, 9), F(46, 9))
    assert F(b_wins[1] ** 2, b_wins[2] * b_wins[3]) == F(34**2, 49 * 46)

    print("Conditioned on B winning: exact dot 3, cosine 1/2")
    print("Conditioned and s=0: exact dot 32/9, cosine 16/25")
    print("Fixed B without a winning condition: exact dot -24")
    print("Tie priority for A converts the B-conditioned minima to infima")
    print("Unread dimension one and s=0: cosine 34/(7 sqrt(46))")


def alignment_regression():
    radii_a = (0, F(1, 4), F(1, 2), F(3, 4), 1)
    radii_b = (*radii_a, 2, 4, 7, 10)
    orientations = ((-1, 0), (1, 0), (0, 1), (F(3, 5), F(4, 5)),
                    (-F(3, 5), F(4, 5)))
    counts = [0, 0]
    for x, y, (c, s) in product(radii_a, radii_b, orientations):
        for b_wins_ties in (False, True):
            z_a, z_b = (x, 0), (y * c, y * s)
            winner, total, norm_a, norm_b = observe_alignment(z_a, z_b, b_wins_ties)
            counts[0] += 1
            assert total >= -24
            if winner == 1:
                counts[1] += 1
                assert total >= 3
                assert total**2 >= F(1, 4) * norm_a * norm_b
                if dot(z_a, z_b) == 0:
                    assert total >= F(32, 9)
                    assert total**2 >= F(16, 25)**2 * norm_a * norm_b
    assert counts == [450, 125]
    print(f"Exact rational configurations {counts[0]}, conditioned winners {counts[1]}")


def affine_alignment():
    a, b = (1, 0), (F(3, 5), F(4, 5))
    u_a, u_b = (0, 1), (F(4, 5), -F(3, 5))
    assert norm_sq(a) == norm_sq(b) == norm_sq(u_a) == norm_sq(u_b) == 1
    assert dot(a, u_a) == dot(b, u_b) == 0
    assert dot(a, b) == F(3, 5)
    z_a, z_b = outer_flat(u_a, a), outer_flat(u_b, b)
    assert dot(z_a, z_b) == -F(9, 25)
    direction = (1, 0, 0, 1, 0, 0, 1)

    def inspect(radius_a, radius_b):
        unread = (scale(radius_a, z_a), scale(radius_b, z_b), scale(0, z_a))
        rows = tuple(p + z for p, z in zip(ALIGNMENT_VISIBLE, unread, strict=True))
        numerators = tuple(dot(row, direction) for row in rows)
        assert numerators == (2, 2, -4)
        scores = [signed_cosine_square(q, norm_sq(row))
                  for q, row in zip(numerators, rows, strict=True)]
        return scores, centered_rows(rows)

    scores, (d_a, d_b, _) = inspect(1, 1)
    assert scores[0] == scores[1] > scores[2]
    assert inspect(1, 0)[0][1] > inspect(1, 0)[0][0]
    assert inspect(0, 1)[0][0] > inspect(0, 1)[0][1]
    alignment = dot(d_a, d_b)
    assert alignment == F(151, 45)
    assert norm_sq(d_a) == norm_sq(d_b) == F(1286, 225)
    assert alignment / norm_sq(d_a) == F(755, 1286)
    print("Affine selection-conditioned alignment attains dot 151/45 and cosine 755/1286.")


def rank_constrained_tie_boundary():
    visible = ((-2, 1), (-2, 1), (1, -4))
    numerators = tuple(dot(p, (1, 1)) for p in visible)
    assert numerators == (-1, -1, -3)
    assert max(range(3), key=lambda i: signed_squared_score(visible[i][:1])) == 2
    # The cap on C still leaves its highest signed squared score below
    # the lowest possible score of either A or B.
    assert signed_cosine_square(numerators[2], 17 + F(1, 4)) < (
        signed_cosine_square(numerators[0], 5)
    )

    def inspect(z_a, z_c):
        assert abs(z_a) <= F(1, 4) and abs(z_c) <= F(1, 2)
        assert z_a * z_c == 0
        residuals = (z_a, 0, z_c)
        rows = tuple(p + (z,) for p, z in zip(visible, residuals, strict=True))
        scores = [signed_cosine_square(q, norm_sq(row))
                  for q, row in zip(numerators, rows, strict=True)]
        actual_winner = max(range(3), key=lambda i: (scores[i], i == 1))
        assert actual_winner == (0 if z_a else 1)
        d_a, _, d_c = centered_rows(rows)
        total = dot(d_c, d_a)
        assert total == -F(68, 9) - F(2, 9) * (z_a**2 + z_c**2)
        return actual_winner, total

    # With A winning strictly, C is on the zero-radius branch. The closed
    # rank-one relaxation also includes the axis on which A ties B.
    strict_winner, strict_minimum = inspect(F(1, 4), 0)
    weak_winner, weak_minimum = inspect(0, F(1, 2))
    assert strict_winner == 0 and weak_winner == 1
    assert strict_minimum == -F(68, 9) - F(1, 72) == -F(545, 72)
    assert weak_minimum == -F(68, 9) - F(1, 18) == -F(137, 18)
    assert weak_minimum < strict_minimum
    # Mixing the axis Grams makes both diagonals positive and the cross
    # entry zero. Its A,C principal minor is positive, so rank one is lost.
    assert F(1, 32) * F(1, 8) == F(1, 256) > 0
    print("Rank-one tie minimum is -545/72 for actual wins and -137/18 after weakening.")


def fixed_set_annular():
    # For N=5 and k=2, row 0 is common to both sets, rows 1 and 2
    # are exchanged, and the other two residuals are zero.
    t, c = F(1, 4), F(1, 20)
    common_radius = F(26, 5)
    common_weight = F(1, 2) - F(1, 5)
    common_length = common_weight * common_radius
    assert common_length == F(39, 25) > 2 * c

    def lower_dot(q):
        return (common_length - c * q)**2 - t**2 * (4 - q**2)

    # The quadratic is minimized at the vertex over planar q in [0,2].
    optimum = c * common_length / (c**2 + t**2)
    assert optimum == F(6, 5) and 0 < optimum < 2
    assert lower_dot(optimum) == F(209, 100)

    def direct_centered_dot(common, left, right):
        zero = scale(0, common)
        mean = mean_gradient((common, left, right, zero, zero))
        negative_mean = scale(-1, mean)
        centered_left = add(scale(F(1, 2), add(common, left)), negative_mean)
        centered_right = add(scale(F(1, 2), add(common, right)), negative_mean)
        return dot(centered_left, centered_right)

    left = (F(3, 5), F(4, 5))
    right = (F(3, 5), -F(4, 5))
    assert norm_sq(left) == norm_sq(right) == 1
    assert rational_sqrt(norm_sq(add(left, right))) == optimum
    assert direct_centered_dot((-common_radius, 0), left, right) == lower_dot(optimum)

    # In one unread dimension the exchange vectors are unit signs.
    line_minimum = min(lower_dot(F(0)), lower_dot(F(2)))
    assert line_minimum == F(5329, 2500) > lower_dot(optimum)
    direct_line = min(direct_centered_dot((common,), (left_sign,), (right_sign,))
                      for common, left_sign, right_sign
                      in product((-common_radius, common_radius), (-1, 1), (-1, 1)))
    assert direct_line == line_minimum
    print("Annular fixed-set dot minimum 209/100 in the plane, 5329/2500 on a line.")


def main():
    print("Rank-two orientation")
    same_subspace_opposite_embeddings()
    distinct_supports()
    orientation_regression()

    print("\nStrict separation and sparse observations")
    strict_two_row_affine()
    forest_cutoff()
    dimension_boundary()
    affine_control()

    print("\nRaw-dot cap reduction")
    nonnegative_threshold_witness()
    planar_counterexample()
    negative_threshold_counterexample()
    print("Cap examples omit the common validation normalizer.")
    lifted_cap_certificate()
    coupled_norm_queries()

    print("\nSelection-conditioned alignment")
    alignment_extrema()
    alignment_regression()
    affine_alignment()
    rank_constrained_tie_boundary()
    fixed_set_annular()


if __name__ == "__main__":
    main()
