"""Small exact examples for the shared-sign guide. No implementation of the two walks."""

from fractions import Fraction as F
from math import log, sqrt


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def mask(s, x):
    return [a * b for a, b in zip(s, x, strict=True)]


def outer(x, y):
    return [a * b for a in x for b in y]


def peak(x):
    return max(map(abs, x))


def code(x, clip=F(9, 10)):
    # Toy group of 16, exact arithmetic and round-to-nearest, ties to even.
    step = clip * peak(x) / 7
    if not step:
        return x
    return [step * min(7, max(-7, round(v / step))) for v in x]


def example():
    u, f = [1] * 4, [1, 1, 1, -1]
    x, y, s = outer(u, u), outer(f, f), outer(u, f)
    w = [[(-1) ** (p & j).bit_count() for j in range(16)] for p in range(16)]

    def transform(signs, v):
        z = mask(signs, v)
        return [F(dot(row, z), 4) for row in w]

    def flip(*indices):
        return [-v if j in indices else v for j, v in enumerate(s)]

    first = transform(s, x)
    second = transform(s, y)
    assert first == outer([2, 0, 0, 0], f) and second == outer(f, [2, 0, 0, 0])
    assert dot(first, second) == dot(x, y) == 4
    assert dot(transform(y, x), transform(x, y)) == 16

    # X's rows and Y's columns are the 16 Walsh shifts of x and y.
    rows = [mask(row, x) for row in w]
    cols = [mask(row, y) for row in w]
    for m in (2, 32):
        limit = sqrt(2 * log(4 * m * 16))  # Both input norms are 4.
        assert 3 < limit < 4
        print(f"m={m}, d=16, peak limit {limit:.6f}")
    print("Mask         peaks    exact dot    90% peak    full peak")
    for name, signs, peaks, clipped, full in [
        ("plain", x, (4, 1), F(18, 5), 4),
        ("y", y, (1, 4), F(18, 5), 4),
        ("s", s, (2, 2), F(18, 5), 4),
        ("two flips", flip(0, 5), (2, 2), F(144, 35), F(32, 7)),
        ("four flips", flip(0, 5, 10, 15), (1, 1), F(18, 5), 4),
    ]:
        left = [transform(signs, v) for v in rows]
        right = [transform(signs, v) for v in cols]
        for i in range(16):
            assert left[i] == [left[0][i ^ j] for j in range(16)]
            assert right[i] == [right[0][i ^ j] for j in range(16)]
            assert (peak(left[i]), peak(right[i])) == peaks
            for j in range(16):
                assert dot(left[i], right[j]) == dot(rows[i], cols[j])
        a, b = left[0], right[0]
        if name == "two flips":
            assert sorted(mask(a, b)) == [-1] * 2 + [0] * 8 + [1] * 6
        assert dot(code(a), b) == clipped
        assert dot(code(a, clip=F(1)), b) == full
        print(f"{name:11}  {peaks}       {dot(a, b)}          {clipped!s:12}{full}")
    print("Checked all 256 product entries under each shared mask.")


def steps():
    # A coarse walk from zero. Freeze a position at its first endpoint.
    def gap(v):
        return sum(1 - x * x for x in v)

    def move(v, direction):
        return tuple(
            x if abs(x) == 1 else x + h * b for x, b in zip(v, direction, strict=True)
        )

    h = F(1, 2)
    state = (0, 0, 0)
    for direction in [(1, -1, -1), (-1, 1, -1), (1, -1, 1)]:
        state = move(state, direction)
    assert state == (h, -h, -1)
    before = gap(state)
    plus = gap(move(state, (1, -1, 1)))
    minus = gap(move(state, (-1, 1, -1)))
    assert (before, plus, minus) == (F(3, 2), 0, 2)
    assert (plus + minus) / 2 == before - 2 * h * h
    print(
        f"Grid gap {before}, proposals {plus} and {minus}, average {(plus + minus) / 2}"
    )

    # After each merge, keep the positive sign on an energy tie.
    a = [[F((-1) ** (i & j).bit_count(), 2) for j in range(4)] for i in range(4)]
    for size, expected in [(1, [1, 1, 1, 1]), (2, [2, 0, 2, 0]), (4, [4, 0, 0, 0])]:
        energy = [
            sum(sum(row[j : j + size]) ** 2 for j in range(0, 4, size)) for row in a
        ]
        assert energy == expected
        print(f"Block size {size}, row energies {expected}")


def packing():
    def residues(v):
        return v % 64, v % 81

    e, f = 3969, 1216
    assert residues(e) == (1, 0) and residues(f) == (0, 1)
    a, b = e - f, e + f
    assert (a, b, a + b) == (2753, 5185, 7938)
    assert residues((a + b) ** 2) == (4, 0)
    assert residues((b - a) ** 2) == (0, 4)
    print(
        f"Packed {(a, b)}, square gives {residues((a + b) ** 2)}, reversed {residues((b - a) ** 2)}"
    )


def dimensions():
    # Qwen4 shapes only. A fixed mask applied to itself gives the all-ones input.
    width, channels, group = 512, 2048, 128
    assert channels - width == 1536  # Tokens to reach the single up-projection cutoff.
    assert width % group == 0 and 32 * (width // group) == group
    m = 1 + channels
    limit = sqrt(2 * log(4 * m * width))
    assert m * width == 1049088 and width * width == 262144
    assert limit < sqrt(width)
    print(f"One-token down projection: {m} vectors, peak limit {limit:.3f} times RMS")
    print(f"Input equal to a fixed Walsh mask: peak {sqrt(width):.3f} times RMS")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    example()
    steps()
    packing()
    dimensions()
