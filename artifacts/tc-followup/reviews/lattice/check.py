"""Exact checks for the shared, subtractively dithered lattice review."""

from fractions import Fraction as F
from itertools import product
from math import floor, prod


HALF = F(1, 2)


def decoded_moments(center, step, order):
    """Integrate the actual coset decoder over one independent fine dither."""
    center, step = F(center), F(step)
    period = step * order
    lo, hi = -step / 2, step / 2
    first = floor((center + lo) / step + HALF)
    last = floor((center + hi) / step + HALF)
    mass = mean = second = wrapped = F(0)
    for nearest in range(first, last + 1):
        lower = max(lo, (nearest - HALF) * step - center)
        upper = min(hi, (nearest + HALF) * step - center)
        if lower >= upper:
            continue
        representative = (nearest % order) * step
        low_shift = floor((representative - upper) / period + HALF)
        high_shift = floor((representative - lower) / period + HALF)
        for shift in range(low_shift, high_shift + 1):
            start = max(lower, representative - (shift + HALF) * period)
            end = min(upper, representative - (shift - HALF) * period)
            if start >= end:
                continue
            probability = (end - start) / step
            offset = representative - shift * period
            x, y = offset - end, offset - start
            mass += probability
            mean += probability * (x + y) / 2
            second += probability * (x * x + x * y + y * y) / 3
            if offset != nearest * step:
                wrapped += probability
    assert mass == 1
    return mean, second, wrapped


def transpose(matrix):
    return list(zip(*matrix, strict=True))


def multiply(left, right):
    columns = transpose(right)
    return [
        [sum(x * y for x, y in zip(row, col, strict=True)) for col in columns]
        for row in left
    ]


def diagonal(entries):
    return [[x if i == j else 0 for j in range(len(entries))] for i, x in enumerate(entries)]


def box_loss(weight, inputs, target, weight_steps, input_steps, order, input_orders=None):
    """Each box coordinate is independent. One physical weight serves every column."""
    def moments(vector, steps, orders):
        entries = list(zip(vector, steps, orders, strict=True))
        assert all(2 * abs(z) <= (size - 1) * d for z, d, size in entries)
        result = [decoded_moments(z, d, size) for z, d, size in entries]
        assert all(wrap == 0 for _, _, wrap in result)
        return result

    rows = [moments(row, weight_steps, (order,) * len(weight_steps)) for row in weight]
    vectors = transpose(inputs)
    if input_orders is None:
        input_orders = [(order,) * len(input_steps)] * len(vectors)
    columns = [moments(col, input_steps, orders) for col, orders in zip(vectors, input_orders, strict=True)]
    loss = F(0)
    for row, targets in zip(rows, target, strict=True):
        for col, original in zip(columns, targets, strict=True):
            mean = variance = F(0)
            for (w, w2, _), (v, v2, _) in zip(row, col, strict=True):
                term = w * v
                mean += term
                variance += w2 * v2 - term * term
            loss += variance + (mean - original) ** 2
    return loss


def check_indices_and_wrap():
    orders = (6, 10)
    words = set()
    for first, second in product(range(orders[0]), range(orders[1])):
        word = first * orders[1] + second
        assert divmod(word, orders[1]) == (first, second)
        words.add(word)
    assert words == set(range(prod(orders)))
    assert (len(words) - 1).bit_length() == 6
    assert decoded_moments(1, 1, 3) == (1, F(13, 12), 0)
    mean, _, wrapped = decoded_moments(F(5, 4), 1, 3)
    assert (mean, wrapped) == (HALF, F(1, 4))
    print("60 rectangular cosets fit 6 bits. At center 5/4 a three-coset field wraps 1/4 and has mean 1/2.")


def check_rotated_field():
    # Z² modulo the sublattice of pairs with even sum uses one parity bit.
    center = F(1, 8)
    for ux, uy in ((F(2, 5), F(9, 20)), (F(2, 5), -F(9, 20)), (F(2, 5), F(0)), (F(0), F(0))):
        nearest_x = floor(center + ux + HALF)
        nearest_y = floor(uy + HALF)
        x, y = (nearest_x + nearest_y) % 2 - ux, -uy
        first = floor((x + y) / 2 + HALF)
        second = floor((x - y) / 2 + HALF)
        x, y = x - first - second, y - first + second
        assert max(abs(x + y), abs(x - y)) <= 1
        changed = (x, y) != (nearest_x - ux, nearest_y - uy)
        assert changed == (ux > HALF - center and abs(uy) > ux)
    # On each of the two triangles, ux runs from 1/2-center to 1/2
    # and the leaking dither interval in uy has length 1/2-ux.
    wrap_probability = 2 * center ** 2 / 2
    assert wrap_probability == F(1, 64)
    print("A one-bit rotated square field at center (1/8, 0) wraps on two triangles of total area 1/64.")


def check_planar_kink():
    # Exact rational upper bounds for the two radicals in the input test.
    assert 17 < F(33, 8) ** 2
    assert 24 ** 2 * 2 < F(47, 8) ** 4
    assert F(33, 8) + F(47, 8) == 10
    assert 2 < F(3, 2) ** 2 and 24 < F(9, 4) ** 4
    assert F(3, 2) + F(9, 4) < 10
    assert 17 > 3 ** 2
    a = [[1, 0], [0, 1], [0, 0]]
    first, second = [2, 2, -4], [2, -2, 0]
    batches = [[first, second], [second, first]]
    targets = [multiply(a, b) for b in batches]
    assert multiply(batches[0], transpose(batches[0])) == diagonal([24, 8])
    assert multiply(batches[1], transpose(batches[1])) == diagonal([8, 24])

    tight_endpoints = {"gauge": [], "capped": []}
    tight_orders = [(2, 10), (2, 10), (10, 10)]
    for period in (10, 3):
        for cosine, sine in ((F(1), F(0)), (F(0), F(1)), (F(3, 5), F(4, 5))):
            axes = [[2 * cosine, -sine], [2 * sine, cosine]]
            inverse = [[cosine / 2, sine / 2], [-sine, cosine]]
            assert multiply(axes, inverse) == diagonal([1, 1])
            bias_left = [[cosine, 0], [sine, 0]]
            bias_right = [[cosine / 2, sine / 2], [0, 0]]
            for model, left, right, low, width in (
                ("gauge", axes, inverse, 51, 12),
                ("capped", bias_left, bias_right, 38, 8),
            ):
                w = multiply(a, left)
                inputs = [multiply(right, b) for b in batches]
                if model == "gauge":
                    assert [multiply(w, v) for v in inputs] == targets
                losses = [
                    box_loss(w, v, c, (2, 2), (2, 8), period)
                    for v, c in zip(inputs, targets, strict=True)
                ]
                expected = [low + width * sine ** 2, low + width * cosine ** 2]
                assert losses == expected
                if period == 10 and cosine in (0, 1):
                    tight_first = box_loss(w, inputs[0], targets[0], (2, 2), (2, 8), 10, tight_orders)
                    assert tight_first == losses[0]
                    tight_endpoints[model].append(losses)
                if period == 10 and cosine == F(3, 5):
                    tight_center = inputs[0][0][0]
                    assert tight_center == F(7, 5)
                    assert decoded_moments(tight_center, 2, 2)[2] == F(1, 5)
                    print(f"At cosine 3/5 and sine 4/5 the {model} losses are {losses[0]}, {losses[1]}.")
        bits = 9 * (period ** 2 - 1).bit_length()
        print(f"All six tested endpoint or interpolating encoders pass their actual rectangular fields at {bits} bits.")

    for model, floor in (("gauge", 57), ("capped", 42)):
        first, second = tight_endpoints[model]
        assert [(x + y) / 2 for x, y in zip(first, second, strict=True)] == [floor, floor]
    assert 6 * (100 - 1).bit_length() + sum((prod(s) - 1).bit_length() for s in tight_orders) == 59
    print("At 59 bits the restricted fields admit both endpoints. Half mixing gives (57, 57) and (42, 42).")


def check_both_frames():
    left = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
    right = [[1, 0, 0], [0, F(3, 5), -F(4, 5)], [0, F(4, 5), F(3, 5)]]
    gauge = multiply(multiply(left, diagonal([4, 2, 1])), transpose(right))
    inverse = multiply(multiply(right, diagonal([F(1, 4), HALF, 1])), transpose(left))
    assert multiply(gauge, inverse) == diagonal([1, 1, 1])
    batches = [diagonal([28, 4, 5]), diagonal([4, 28, 5])]
    fine = [(F(5, 2), 2, 14), (F(5, 2), 14, 2)]
    losses = [
        box_loss(gauge, multiply(inverse, b), b, (2, 2, 2), steps, 50)
        for b, steps in zip(batches, fine, strict=True)
    ]
    c = F(825, 16)
    budget = c + 444 - 144 * (1 + F(16, 25))
    assert losses == [2 * (c + 300) - budget, budget]
    assert budget not in {c + 156, c + 300, c + 444}
    print(f"Independent rotations in two different repeated blocks give losses {losses[0]}, {losses[1]} at 153 bits.")


def check_scalar_endpoints():
    a = [[1], [0], [0]]
    batches = [[[4, 0, 0]], [[1, 0, 0]]]
    targets = [multiply(a, b) for b in batches]
    for gain, expected in ((1, [18, 3]), (2, [9, F(21, 4)])):
        weight = multiply(a, [[gain]])
        losses = [
            box_loss(weight, multiply([[F(1, gain)]], b), c, (2,), (2,), 10)
            for b, c in zip(batches, targets, strict=True)
        ]
        assert losses == expected
    zeros = [[0], [0], [0]]
    assert [box_loss(zeros, [[0, 0, 0]], c, (2,), (2,), 10) for c in targets] == [17, 2]
    for root in (F(1001, 1000), F(11, 10), F(2), F(4)):
        price = (root ** 2 - 1) / 15
        gauge_bound = (1 + 2 * root - (1 - price) * 3) / price
        bias_bound = (2 * root - (1 - price) * 2) / price
        assert gauge_bound == 3 + 30 / (root + 1) < 18
        assert bias_bound == 2 + 30 / (root + 1) < 17
    print("The endpoint costs are (18, 3) and (17, 2). Each endpoint support supremum requires a right limit.")


def check_rectangular_bias():
    a = [[1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]
    batches = [
        [[4, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0]],
        [[2, 0, 0], [0, 0, 1], [1, 0, 0], [0, 0, 0]],
    ]
    targets = [multiply(a, b) for b in batches]
    for scale, order, expected in ((1, 10, [39, 33]), (0, 10, [46, 34]), (0, 1, [46, 34])):
        left = diagonal([scale, 0, 0, 0])
        right = diagonal([scale * HALF, 0, 0, 0])
        losses = [
            box_loss(multiply(a, left), multiply(right, b), c, (2,) * 4, (2, 4, 6, 8), order)
            for b, c in zip(batches, targets, strict=True)
        ]
        assert losses == expected
    print("With three rows and columns and four inner directions the common maps give (39, 33) at cap one and (46, 34) at cap zero.")


def check_rank_boundary():
    full = [[1, 0], [0, 1], [0, 0]]
    balanced = [[1, 1], [0, 0], [0, 0]]
    batches = [[[4, 0, 0], [0, 0, 0]], [[1, 0, 0], [0, 0, 0]]]
    targets = [multiply(full, b) for b in batches]
    assert [multiply(balanced, b) for b in batches] == targets
    for epsilon in (F(1), HALF, F(1, 10), F(1, 100)):
        gauge = diagonal([1, epsilon])
        # The gauge fixes both inputs on the first coordinate.
        losses = [
            box_loss(multiply(full, gauge), b, c, (2, 2), (2, 2), 10)
            for b, c in zip(batches, targets, strict=True)
        ]
        assert losses == [19 + epsilon ** 2, 4 + epsilon ** 2]
    gauge = [[1, 1], [0, -1]]
    assert multiply(gauge, gauge) == diagonal([1, 1])
    losses = [
        box_loss(multiply(balanced, gauge), multiply(gauge, b), c, (2, 2), (2, 2), 10)
        for b, c in zip(batches, targets, strict=True)
    ]
    assert losses == [19, 4]
    print("Identical products and fields give (19+e², 4+e²) along a full-weight-rank sequence, and exactly (19, 4) with balanced rank one.")


if __name__ == "__main__":
    check_indices_and_wrap()
    check_rotated_field()
    check_planar_kink()
    check_both_frames()
    check_scalar_endpoints()
    check_rectangular_bias()
    check_rank_boundary()
