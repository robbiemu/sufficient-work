"""Check small sparse source examples against the fixed codes and loss formulas."""

from fractions import Fraction as F

from count import A, B, D, H, M, OFFSET, PEAK, S, displacement, dot
from counts import whole
from replay import UNIT, gains, losses, tensors


def clip(value, cap):
    return max(-cap, min(cap, round(value)))


def common(x, ideal):
    fields = [None] * 19
    actual = [0] * 19
    for j in [0, 1, *range(3, 19), 2]:
        target = ideal[j] if j != 2 else x - dot(A, actual)
        stride = F(15, 256 if j <= 2 else 512)
        k = clip(target / stride, 512) if j < 7 else 0
        residual = target - k * stride
        anchor = clip(residual / F(7, 16384), 256)
        residual -= anchor * F(7, 16384)
        bias = clip(residual / F(13, 524288), 36*256) if j <= 2 else 0
        actual[j] = target - residual + bias * F(13, 524288)
        fields[j] = k, anchor, bias
        assert abs(actual[j] - ideal[j]) <= F(1, 128 if j == 2 else 4096)
    error = whole(S * (dot(A, actual) - x))
    assert abs(error) < D
    return fields, error


def private(distance, ideal, top):
    fields = [[-256] * 4 for _ in A]
    order = sorted(range(19), key=lambda j: (B[j] + ideal[j]) / A[j], reverse=top)
    free = [(j, f) for j in order for f in range(4) if j >= 2 or f != 3]
    for j, f in free:
        step = whole(A[j] * tensors.FIELD_WEIGHTS[f] * 2**81)
        used = min(512, distance // step)
        distance -= used * step
        fields[j][f] += used
        if used != 512:
            break
    for j in (1, 0):
        step = whole(A[j] * 91 * 2**81)
        used = min(512, distance // step)
        distance -= used * step
        fields[j][3] += used
    assert 0 <= distance < 2**77
    return fields, distance


def source(task, x, words, ideal, top):
    sign = 1 - 2*task
    raw = tensors.activation_columns([0] * len(words), task, [0]*4)
    shared, error = common(x, ideal)
    for j, (k, anchor, bias) in enumerate(shared):
        n, h = tensors.HIGH_DRIVES[j]
        col = {0: sign * anchor * 1024, 1: 127 * (UNIT//8)}
        col.update(dict.fromkeys(tensors.HIGH[:n], h))
        for address in tensors.HIGH[:abs(k)]:
            change = sign * (1 if k > 0 else -1) * UNIT // (16 if j <= 2 else 32)
            col[address] = col.get(address, 0) + change
        for address in tensors.BIAS:
            amount = max(-256, min(256, bias))
            col[address] = sign * (amount * 1024 if j <= 2 else 127 * (UNIT//8))
            bias -= amount
        assert bias == 0
        raw[13+j] = col
    for tile, word in enumerate(words):
        fields, low = private(word - error, ideal, top)
        base = 584 + 4*tile
        for j, values in enumerate(fields):
            raw[13+j].update((base+f, sign*v*1024) for f, v in enumerate(values))
        for j, lane in enumerate(tensors.LANES):
            value = sign * (128 + ((low >> (7*j)) & 127)) * 2**(22+lane.x_tick)
            for col in ([2*j, 2*j+1] if j < 2 else [j+2]):
                raw[col][base] = raw[col][base+1] = -value if j < 2 and col % 2 else value
    return raw


def main():
    examples = [-H, F(-301, 128), F(0), H-OFFSET, H-F(1, S)]
    words = [D, M//2, M-1-D]
    tests = 0
    for task in (0, 1):
        sign = 1 - 2*task
        intercept = gains(losses(source(task, 0, [0], [F(0)]*19, False), task, 1))[0]
        for x in examples:
            lo = displacement(x, 0, False)
            hi = displacement(x, -PEAK if x < H-OFFSET else PEAK, True)
            expected = [intercept + sign * 32 * (word + whole(S*x)) for word in words]
            totals = []
            for j, ideal in enumerate((lo, [(a+b)/2 for a, b in zip(lo, hi)], hi)):
                raw = source(task, x, words, ideal, j == 2)
                table = losses(raw, task, len(words))
                assert gains(table) == expected
                total = sum(b for _, b in table)
                totals.append(total)
                for c in range(7, 13):
                    raw[c].update(dict.fromkeys([*tensors.HIGH, *tensors.BIAS],
                                                sign * UNIT // (64 if c < 12 else 16)))
                filled = losses(raw, task, len(words))
                assert gains(filled) == expected
                change = sum(b for _, b in filled) - total
                assert change > 1199 * 52 * len(words) * 2**88 and change % 256 == 0
                tests += 2
            assert len({t % 256 for t in totals}) == 1
            if x == 0:
                print("Task and zero-shift baseline increase in loss ticks", task+1,
                      (totals[-1] - totals[0]) // 256)
    print("Three-tile source checks including filled early columns", tests)


if __name__ == "__main__":
    main()
