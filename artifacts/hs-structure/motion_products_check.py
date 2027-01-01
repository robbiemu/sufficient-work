"""Small integer replays for motion-products.md.

Run with python3 -B artifacts/hs-structure/motion_products_check.py.
The oracle deliberately selects the positions and signs of each fractional
answer. Only the oracle and the independent final comparisons access A.
"""

from math import ceil, isqrt, log


def walsh(i, j):
    return 1 - 2 * ((i & j).bit_count() % 2)


def apply(matrix, x):
    return [sum(a * b for a, b in zip(row, x)) for row in matrix]


def source(matrix, support, step, noise_scale):
    # v has denominator 8. Use only the first half, neglecting higher indices.
    t = len(matrix)
    u = [0] * t
    for i in support[:(len(support) + 1) // 2]:
        u[i] = (4 + (i + 3*step) % 5) * walsh(i, step)
    assert sum(x*x for x in u) >= 8 * len(support)  # rho = 1/8
    b = [noise_scale * x + 8 * walsh(i, step + 1)
         for i, x in enumerate(apply(matrix, u))]
    return u, b  # denominator 8 * noise_scale, noise exactly 1 / noise_scale


def partial(t, selected, oracle):
    # All positions use denominator scale. The square roots in the potential
    # are enclosed by consecutive integers after a common rescaling.
    levels = 2 * (16*t - 1).bit_length()
    cap = ceil(256 * levels * log(4*t) * 8)
    noise_scale = 4 * cap
    scale = 1 << (levels + 4)
    one = 1 << 80
    x, image = [0] * t, [0] * t
    count = 0

    def term(z):
        assert abs(z) <= scale
        return isqrt((scale - abs(z)) * one**2 // scale)

    def value(y):
        return sum(term(y[j]) for j in selected)

    while (before := value(x)) > one // 4:
        bins = [[] for _ in range(levels)]
        for j in selected:
            gap = scale - abs(x[j])
            if gap > scale >> levels:
                r = (scale.bit_length() - 1) - (gap - 1).bit_length()
                bins[r].append(j)
        r = max(range(levels), key=lambda i: sum(term(x[j]) for j in bins[i]))
        size = 1 << (len(bins[r]).bit_length() - 1)
        support = bins[r][:size]
        u, b = oracle(support, count, noise_scale)
        factor = (scale >> r) // 16
        direction = [factor * z for z in u]
        proposals = [[a + sign * z for a, z in zip(x, direction)] for sign in (1, -1)]
        scores = [value(y) for y in proposals]
        choice = int(scores[1] < scores[0])
        x = proposals[choice]
        factor *= 1 - 2 * choice
        image = [a + factor * z for a, z in zip(image, b)]
        # This verifies the required contraction even in a numerical tie.
        period = 256 * levels * 8
        assert (scores[choice] + t) * period <= before * (period - 1)
        count += 1
        assert count <= cap

    s = [(1 if x[i] >= 0 else -1) if i in selected else 0 for i in range(t)]
    assert 16 * sum(abs(a * scale - z) for a, z in zip(s, x)) <= scale
    unit = scale * noise_scale
    return s, [(a + unit//2) // unit for a in image], count


def recover(z, oracle):
    t = len(z)
    bits = (2*t*max(1, max(map(abs, z)))).bit_length()
    y = [0] * t
    total = 0
    for i in range(bits):
        u, b, calls = partial(t, [j for j, x in enumerate(z) if x % 2], oracle)
        total += calls
        z = [(a - s)//2 for a, s in zip(z, u)]
        y = [a + (s << i) for a, s in zip(y, b)]
    h = 1 << (bits - 1)
    return [(a + h) % (2*h) - h for a in y], total


def rounding():
    for t in (1, 4, 16, 32):
        a = [[walsh(i, j) * walsh(j, 7) for j in range(t)] for i in range(t)]
        counts = []
        for z in ([1]*t, [0]*(t-1) + [-5], [(j*17+21) % 53 - 26 for j in range(t)]):
            result, count = recover(z, lambda *args: source(a, *args))
            assert result == apply(a, z)
            counts.append(count)
        print("exact products at order", t, "calls", counts)


def private_block(flip):
    t = 4
    def entry(x, y):
        a, u, i = x//(4*t), (x//t) % 4, x % t
        b, v, j = y//(4*t), (y//t) % 4, y % t
        phase = -1 if a == b == 0 and j == flip else 1
        return phase * walsh(u, b) * walsh(a, v) * walsh(i, j)
    return [[entry(x, y) for y in range(16*t)] for x in range(16*t)]


def boundary():
    public = private_block(None)
    for flip in range(4):
        a = private_block(flip)
        assert apply(a, [1]*64) != apply(public, [1]*64)
        for i, row in enumerate(a):
            assert apply(a, row) == [64 * (j == i) for j in range(64)]
        for table, known in ((a, public), (list(zip(*a)), list(zip(*public)))):
            assert all(row[16:] == ref[16:] for row, ref in zip(table, known))
            for offset in range(4):
                live = [16 + offset + 4*j for j in range(4)]
                outputs = [(i + offset) % 64 for i in range(32)]
                for mask in range(16):
                    v = [0] * 64
                    for j, p in enumerate(live):
                        v[p] = 1 - 2*((mask >> j) & 1)
                    response = apply(known, v)
                    if sum(response[i]**2 for i in outputs) <= 128:
                        break
                else:
                    raise AssertionError("no fair energy choice")
                assert 2*max(map(abs, response))**2 <= 64
                assert response == apply(table, v)
    print("order-64 hidden block and transpose, four single-column changes")


if __name__ == "__main__":
    rounding()
    boundary()
