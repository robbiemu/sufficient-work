"""Odd coefficients versus actual masks in an orthogonal sign basis."""

from itertools import product


def walsh_transform(x):
    out = x.copy()
    width = 1
    while width < len(out):
        for start in range(0, len(out), 2 * width):
            for a in range(start, start + width):
                b = a + width
                out[a], out[b] = out[a] + out[b], out[a] - out[b]
        width *= 2
    return out


def peak(x, signs):
    return max(map(abs, walsh_transform([a * s for a, s in zip(x, signs)])))


def check(r, count):
    t = 1 << r
    d = t * t
    even = (d - 1) // 3
    g = [(-1) ** ((j & (j >> 1) & even).bit_count()) for j in range(d)]
    assert walsh_transform(g) == [t * s for s in g]
    negative = [j for j in range(d) if g[j] < 0]
    assert count <= len(negative) == (d - t) // 2
    chosen = set(negative[:count])
    x = [1 if j in chosen else 3 for j in range(d)]
    odd = [-3 if j in chosen else g[j] for j in range(d)]
    assert peak(x, odd) == 3 * t
    assert peak(x, g) == 3 * t + 2 * count  # clipping attains the row-zero lower bound
    norm2 = sum(a * a for a in x)
    assert norm2 == 9 * d - 8 * count
    other = [(-1) ** (((j & (t - 1)) & (j >> r)).bit_count()) for j in range(d)]
    alternate = peak(x, other)
    print(d, "norm squared", norm2, "odd", peak(x, odd),
          "clipped", peak(x, g), "alternate", alternate)
    if r == 1:
        assert min(peak(x, s) for s in product((-1, 1), repeat=d)) == 8
    if r == 4:
        assert alternate == 88 and peak(x, g) == 176
        # 0.6931 < ln(2) < 0.6932, by the atanh series at 1/3.
        assert 157**2 * 10000 < 20 * norm2 * 6931
        assert 20 * norm2 * 6932 < 158**2 * 10000
        assert 176 - 6 * 3 == 158
        flips = {0, 1, 2, 4}
        assert flips.isdisjoint(chosen)
        repaired = [-s if j in flips else s for j, s in enumerate(g)]
        assert peak(x, repaired) == 152
        print("minimum extra flips", len(flips), "repaired peak", peak(x, repaired))


if __name__ == "__main__":
    check(1, 1)
    check(4, 64)
    check(6, 512)
