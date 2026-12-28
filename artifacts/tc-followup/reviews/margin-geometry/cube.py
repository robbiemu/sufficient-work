"""Check decoding on all four block types, in units of 1/320."""
from fractions import Fraction as F
from itertools import combinations, product


def check():
    low, high = 255, 257
    a, b, c, spare = (1+F(1, 320*i) for i in range(1, 5))
    x = [1, 1, 1, a, a, 1/a, 1/a, b, 1/b, 1/b, c, 1/c]+[spare]*51
    assert len(x) == 63 and F(319, 320) <= min(x) <= max(x) <= F(321, 320)
    pairs = list(combinations(range(len(x)), 2))
    free = [(i, j) for i, j in pairs if x[i]*x[j] == 1]
    assert free == [(0, 1), (0, 2), (1, 2), (3, 5), (3, 6), (4, 5), (4, 6),
                    (7, 8), (7, 9), (10, 11)]
    # Choose admissible endpoint entries on all the other pairs.
    z = {(i, j): high if x[i]*x[j] < 1 else low for i, j in pairs}
    for i, j in pairs:
        p = x[i]*x[j]
        assert (z[i, j]**2 >= high**2*p) == (p < 1)
        assert (z[i, j]**2 <= low**2*p) == (p >= 1)

    def centered_reply(start, weights):
        # 320 times a squared norm divided by gamma, less the known diagonal.
        terms = list(enumerate(weights, start))
        return 2*sum(u*v*z[i, j] for (i, u), (j, v) in combinations(terms, 2))

    linear, norms = set(), set()
    for values in product((low, high), repeat=len(free)):
        z.update(zip(free, values, strict=True))
        linear.add(sum(t << j for j, t in enumerate(values)))
        clique = centered_reply(0, [1, 2, 4])
        plus = centered_reply(3, [1, 2, 1, 4])
        minus = centered_reply(3, [1, 2, -1, -4])
        star = centered_reply(7, [3, 1, 2])
        pair = centered_reply(10, [1, 1])
        norms.add((clique, plus-minus, star, pair))
    assert len(linear) == len(norms) == 1024
    centers = sorted(6*(u+2*v) for u, v in product((low, high), repeat=2))
    assert all(y-x > 4*(high-low) for x, y in zip(centers, centers[1:]))
    print("forced pairs", len(pairs)-len(free), "endpoint pairs", len(free))
    print("distinct linear codes", len(linear), "distinct squared-norm codes", len(norms))
    print("star gap", centers[1]-centers[0], "nuisance width", 4*(high-low), "in units of 1/320")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check()
