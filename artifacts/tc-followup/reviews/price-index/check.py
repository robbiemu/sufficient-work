"""Review integer block boundaries, packet padding, tie thresholds and prefix endpoints."""
from itertools import groupby, product
from pathlib import Path
import sys

FOLLOWUP = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(FOLLOWUP / "codec"))
import codec
import replay
import small


def rejects(operation, message):
    try:
        operation()
    except ValueError as error:
        assert str(error) == message
    else:
        raise AssertionError(f"Expected {message}")


def check_layout(data, tiles, bins):
    """Enumerate vectors and every integer address using the public affine bounds."""
    _, z0, z1, h0, h1, k, square = data
    den, step, unit = codec.D, codec.STEP, codec.UNIT
    menu = list(product((0, 16, 32), repeat=2))
    model = codec.Coder(data, tiles, menu, bins)
    n = (h1 - h0) // codec.T + 1
    last_shift = (z1 - z0) // codec.T
    first_shift = {}
    for shift in range(last_shift + 1):
        for word in product(range(n), repeat=tiles):
            vector = tuple(shift + d for d in word)
            first_shift.setdefault(vector, shift)

    leaves = []
    for vector, shift in first_shift.items():
        word = tuple(d - shift for d in vector)
        minimum = min(word) if shift else 0
        gains = [k + z0 + h0 + codec.T * d for d in vector]
        gain = sum(gains)
        high = tiles * h0 + codec.T * sum(word)
        private = (high - codec.T * tiles * minimum, high) if shift else (tiles * h0, tiles * h1)
        lowers, uppers = [], []
        for i, j, lower, upper in model.bounds:
            offsets = [den * (i * gain + (j - i) * h) for h in private]
            lowers.append(lower - max(offsets))
            uppers.append(upper - min(offsets))
        leaves.append((shift, minimum, word, gains, lowers, uppers))

    groups = [(0, 0)] + [(1 + i * last_shift // bins, (i + 1) * last_shift // bins) for i in range(bins)]
    ordered = sorted(leaves)
    mass = used = holes = carries = empty = 0
    for left, right in groups:
        group = [leaf for leaf in ordered if left <= leaf[0] <= right]
        if not group:
            continue
        lo = max(range(len(menu)), key=lambda i: sum(leaf[4][i] for leaf in group))
        hi = min(range(len(menu)), key=lambda i: sum(leaf[5][i] for leaf in group))
        for shift, _, word, gains, lowers, uppers in group:
            length = unit + uppers[hi] - lowers[lo]
            assert length >= unit
            start, stop = mass // unit, (mass + length) // unit
            mass += length
            carries += stop - start > length // unit
            vector = [shift + digit for digit in word]
            assert model.traverse(vector=vector) == (shift, list(word), start, stop)
            first = -(-max(lowers) // den**2)
            first += (square - sum(gains) - first) % step
            last = min(uppers) // den**2
            sites = range(first, last + 1, step)
            assert len(sites) <= stop - start
            empty += len(sites) == 0
            for address in range(start, stop):
                assert model.traverse(code=address) == (shift, list(word), start, stop)
                ordinal = address - start
                if ordinal < len(sites):
                    loss = sites[ordinal]
                    assert model.unpack(address) == (loss, gains)
                    assert model.pack(loss, gains) == address
                    used += 1
                else:
                    rejects(lambda: model.unpack(address), "unused baseline index")
                    holes += 1
    assert used + holes == model.radix == mass // unit
    print("Tiles, alphabet, shifts, leaves, aligned, holes, carries, empty leaves",
          tiles, n, last_shift + 1, len(leaves), used, holes, carries, empty)
    return holes, carries, empty


def check_wire():
    models = [codec.model(task) for task in (0, 1)]
    left, right = (model.radix for model in models)
    end = left * right
    size = 1991
    assert 1 << 15927 < end < 1 << (size * 8)
    for length in (0, size - 1, size + 1):
        rejects(lambda: codec.decode(bytes(length)), "wrong length")
    for index in (end, 2**(size * 8) - 1):
        rejects(lambda: codec.decode(index.to_bytes(size, "big")), "out of range")
    samples = (("zero", 0), ("one", 1), ("r-1", right - 1), ("r", right),
               ("r+1", right + 1), ("top bit", 1 << 15927), ("product-1", end - 1))
    accepted = []
    for label, index in samples:
        wire = index.to_bytes(size, "big")
        try:
            expected = tuple(model.unpack(j) for model, j in zip(models, divmod(index, right), strict=True))
        except ValueError as error:
            assert str(error) == "unused baseline index"
            rejects(lambda: codec.decode(wire), "unused baseline index")
        else:
            actual = codec.decode(wire)
            assert actual == expected and codec.encode(actual) == wire
            accepted.append(label)
    assert "zero" in accepted and "r" in accepted
    print("Wire samples accepted", ", ".join(accepted))
    print("Wire samples tested, wrong lengths, out-of-range addresses", len(samples), 3, 2)


def check_thresholds():
    """Use a direct ceiling oracle with adversarial labels in a run of three ties."""
    pairs = ((2, 20), (1, 20), (4, 21), (1, 22), (1, 22), (1, 22))
    costs, gains = zip(*pairs)
    limit = (1 << 138) - 1
    for baseline in (0, limit - sum(costs)):
        table = []
        for mask in range(1 << len(pairs)):
            chosen = [i for i in range(len(pairs)) if mask & (1 << i)]
            table.append((baseline + sum(costs[i] for i in chosen), 200 - sum(gains[i] for i in chosen)))

        def oracle(ceiling):
            feasible = [(loss, mask) for mask, (cost, loss) in enumerate(table) if cost <= ceiling]
            if not feasible:
                return None
            loss = min(x for x, _ in feasible)
            tied = [m for x, m in feasible if x == loss]
            return loss, (max(tied) if tied[0].bit_count() % 2 else min(tied))

        budgets, losses, masks = [], [], []
        for count in range(len(pairs) + 1):
            before, after, decisions = -1, limit, 0
            while after - before > 1:
                mid = (before + after) // 2
                result = oracle(mid)
                if result is not None and result[1].bit_count() >= count:
                    after = mid
                else:
                    before = mid
                decisions += 1
            assert decisions == 138
            loss, mask = oracle(after)
            budgets.append(after)
            losses.append(loss)
            masks.append(mask)
        assert (budgets[0], losses[0], masks[0]) == (baseline, 200, 0)
        assert masks[1] & masks[2] != masks[1]
        steps = [(budgets[j] - budgets[j - 1], losses[j - 1] - losses[j]) for j in range(1, len(budgets))]
        recovered = [None] * len(pairs)
        start = 0
        for pair, copies in groupby(steps):
            stop = start + sum(1 for _ in copies)
            for i in range(len(pairs)):
                if (masks[stop] ^ masks[start]) & (1 << i):
                    recovered[i] = pair
            start = stop
        assert tuple(recovered) == pairs
    # With equality in the count-preference bound, two different counts can tie.
    boundary = []
    for mask in range(8):
        chosen = [i for i in range(3) if mask & (1 << i)]
        if sum((3, 1, 2)[i] for i in chosen) <= 3:
            boundary.append((sum((2, 1, 1)[i] for i in chosen), mask))
    best = max(gain for gain, _ in boundary)
    assert [mask for gain, mask in boundary if gain == best] == [1, 6]
    print("Recovered labels at each of two extreme baselines, binary decisions per threshold", len(pairs), 138)


def check_bank():
    g = 76
    physical_loss = 1 << 88
    unit = codec.pk.UNIT
    allowed_magnitudes = set(codec.pk.BF16) | {0}
    weights = codec.pk.tensors.weight_rows(0)[-1][1]
    for start in (28, 30, 32):
        total = 0
        for count in range(1, 541 - start):
            total += weights[start + count - 1]
            expected = (count // 2 + (129 if count % 2 else 0)) * unit // 128
            assert total == expected and total <= 3 * unit
    assert sum(weights[j] for j in range(28, 28 + 511)) == 3 * unit
    assert sum(weights[j] for j in range(28, 28 + 512)) == 2 * unit
    for task, sign in enumerate((1, -1)):
        _, z0, z1, h0, h1, k, _ = codec.pk.geometry(task, g)
        minimum = k + z0 + h0 if task == 0 else -(k + z1 + h1)
        assert minimum > 80192465 * physical_loss
        assert h1 - h0 < 1277318 * physical_loss
        assert minimum > 37 * (h1 - h0)
        words = [0] * g
        source = replay.make(words, task, sign * 194048, sign * 508, stage=-3 * sign)
        original = codec.pk.tensors.activation_columns(words, task, [0] * 4)
        assert all(abs(value) in allowed_magnitudes for col in source for value in col.values())
        assert tuple(codec.pk.quant(col, 127) for col in source) == replay.public(task, g)
        delta = [source[15][j] - original[15][j] for j in range(28, 540)]
        assert delta == [sign * (unit // 16)] * 511 + [0]
        assert codec.pk.dot(weights, source[15]) == codec.pk.dot(weights, original[15])
    print("Prefix weight at 511 and 512, fixed-bank sources with exact cancellation", 3, 2, 2)


if __name__ == "__main__":
    assert __debug__
    holes, carries, _ = check_layout(small.makesmall(2), 2, 2)
    assert holes and carries
    # One private digit, four shifts, and interior gains with no aligned baseline.
    degenerate = ({(0, 16, 0, 0, 3, 0): 1}, 0, 96, 0, 0, -9, 0)
    holes, carries, empty = check_layout(degenerate, 1, 9)
    assert holes and carries and empty == 2
    # Both ranges are singletons.
    check_layout(({(0, 0, 0, 0, 3, 0): 1}, 0, 0, 0, 0, -9, 0), 1, 9)
    check_wire()
    check_thresholds()
    check_bank()
