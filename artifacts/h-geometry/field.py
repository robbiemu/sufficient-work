"""Replay the first batch of twobatch.md on column 117 at 2^(n-r) = 32sD.

Run python3 -B artifacts/h-geometry/field.py. Coefficients and votes use
integer units of 1/D throughout. This checks one column, not the probe bound.
"""

from collections import Counter


n, r, s, P, D, Q = 8, 1, 1, 4, 4, 1024
shifts = [0] + [1 << i for i in range(n)]


def dot(a, b):
    return (a & b).bit_count() & 1


def multiply(a, b):
    # Polynomial basis, constant term in the low bit.
    product = 0
    while b:
        if b & 1:
            product ^= a
        b >>= 1
        a <<= 1
        if a & Q:
            a ^= Q | 9  # t^10 + t^3 + 1
    return product


def linear_map(columns):
    values = [0]
    for column in columns:
        values += [v ^ column for v in values]
    return values


def rounded_walsh(samples):
    step = 1
    while step < Q:
        for start in range(0, Q, 2 * step):
            for i in range(start, start + step):
                a, b = samples[i], samples[i + step]
                samples[i], samples[i + step] = a + b, a - b
        step *= 2
    return [(D * v + Q // 2) // Q for v in samples]  # ties upward


def votes(image, buckets):
    for omega, weight in enumerate(buckets[0]):
        if not weight:
            continue
        candidate = 0
        for i, shifted in enumerate(buckets[1:]):
            if shifted[omega] == -weight:
                candidate |= 1 << i
            elif shifted[omega] != weight:
                break
        else:
            if image[candidate] == omega:
                yield candidate, weight


def check():
    assert 1 << (n - r) == 32 * s * D and Q == 32 * n * s * D
    rows = range(1 << n)
    clean = [1 - 2 * (dot(y, 117) ^ (dot(y, 6) & dot(y, 10))) for y in rows]
    spectrum = {115: 2, 117: 2, 121: -2, 127: 2}
    assert len(spectrum) == P
    for y in rows:
        assert D * clean[y] == sum(w * (-1)**dot(y, f) for f, w in spectrum.items())
    # All four frequencies restrict to the odd label on V = {0, 1}.
    observed = [-clean[y] if y in (0, 1) else clean[y] for y in rows]

    errors, collisions, counts = [], [], Counter()
    for alpha in range(Q):
        powers = [1]
        for _ in range(n - 1):
            powers.append(multiply(powers[-1], alpha))
        image = linear_map(powers)
        transpose = linear_map([sum(dot(p, 1 << j) << i for i, p in enumerate(powers))
                                for j in range(10)])
        if len({image[f] for f in spectrum}) < P:
            collisions.append(alpha)
        buckets = []
        correct = True
        for e in shifts:
            # Keep every z occurrence even if physical rows repeat.
            rounded = rounded_walsh([observed[e ^ y] for y in transpose])
            expected = [0] * Q
            for f, w in spectrum.items():
                expected[image[f]] += w * (-1)**dot(e, f)
            correct &= rounded == expected
            buckets.append(rounded)
        if not correct:
            errors.append(alpha)
        ballot = list(votes(image, buckets))
        if alpha == 0:
            assert ballot == [(137, -D)]
        counts.update(ballot)

    assert errors == [0, 1, 236, 237] and collisions == [0, 1]
    winners = {pair: k for pair, k in counts.items() if 2 * k > Q}
    assert winners == {pair: 1020 for pair in spectrum.items()}
    print("correct maps", Q - len(errors), "errors", errors, "collisions", collisions)
    print("majority votes (frequency, quarters)", sorted(winners.items()))


if __name__ == "__main__":
    check()
