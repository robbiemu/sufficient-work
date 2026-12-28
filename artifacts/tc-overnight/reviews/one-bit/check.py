"""Independent sign-cell and planar checks. All arithmetic is exact."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def gains(policy, show_coin):
    # Two rows, two independent rank-one columns, one independent fair coin.
    # Source moments are given as pairs (G mu, G a) for y = mu + a Z.
    sources = (((0, -3), (3, 0)), ((2, 1), (3, 3)))
    assert [sum(x*x for pair in t for x in pair) for t in sources] == [18, 23]
    cells = defaultdict(list)
    for coin, i, j, k, l, z, w in product((-1, 1), repeat=7):
        rows = ((i, j), (k, l))
        u, v = (i, l) if coin == 1 else (j, k)
        send = policy == "full" or (policy == "adaptive" and u == v)
        labels = (u*z if send else 1, v*w)
        for r, (x, y) in enumerate(rows):
            for t, ((a, b), (c, d)) in enumerate(sources):
                # Integrate out all magnitudes before grouping by transcript.
                # The two coefficients multiply sqrt(alpha) and alpha.
                key = (t, r, coin if show_coin else None, u, v, labels)
                cells[key].append((x*a+y*b, (x*c+y*d)*(z, w)[t]))
    out = [[0, 0, 0] for _ in sources]
    for (t, *_), cell in cells.items():
        a, b = map(sum, zip(*cell))
        for h, term in enumerate((a*a, 2*a*b, b*b)):
            out[t][h] += F(term, 128*2*len(cell))
    return out


def check_cells():
    for mode, q in (("zero", F(0)), ("full", F(9, 2)), ("adaptive", F(9, 4))):
        assert gains(mode, True) == [[F(9, 2), 0, q], [F(5, 2), 0, 9]]
        assert gains(mode, False) == [[F(9, 4), 0, q/2], [F(9, 4), 0, 9]]
    print("128 sign and coin atoms per policy, 3 policies, 2 decoder information sets")
    print("adaptive first gain, coin revealed 9/2 alpha + 9/4 alpha^2")
    print("adaptive first gain, coin hidden   9/4 alpha + 9/8 alpha^2")


def check_budget():
    # In the orthonormal basis a and (4/5,-3/5), the ratio y/x is t.
    c, d, t = F(3, 5), F(4, 5), F(3, 4)
    b = 1/(1+t*t)
    f = b*(c+d*t)**2
    # Compare coefficients of V*(1+t'^2) - lambda - (c+d*t')^2
    # to K*(t'-t)^2 for every competing ratio t', including infinity.
    k = c*d/t
    value = d*d+k
    lam = value-c*c-k*t*t
    assert (value-lam-c*c, -2*c*d, value-d*d) == (k*t*t, -2*k*t, k)
    assert k > 0 and value-lam*b == f
    assert (f, b, lam) == (F(576, 625), F(16, 25), F(14, 25))
    # At b=1 the endpoint slack has first diagonal entry zero for all lambda.
    assert -(c*d)**2 == F(-144, 625)
    print("interior gains", f, b, "multiplier", lam)
    print("endpoint determinant", -(c*d)**2, "for every finite multiplier")


def check_lines():
    # Pairs denote the line through (x, sqrt(3)*y).
    axes = ((1, 0), (1, 1), (-1, 1))

    def gains_for_line(x, y):
        return [F((a*x+3*b*y)**2, (a*a+3*b*b)*(x*x+3*y*y)) for a, b in axes]

    # Polynomial coefficients in x^2, xy and y^2, summed over tasks.
    forms = [[F(v, a*a+3*b*b) for v in (a*a, 6*a*b, 9*b*b)] for a, b in axes]
    total = list(map(sum, zip(*forms)))
    assert total == [F(3, 2), 0, F(9, 2)]
    # On 0 <= y <= x the third gain is at most 1/4.
    # Its slack times 4*(x^2+3*y^2) equals 6*y*(x-y).
    assert [v-4*w for v, w in zip((1, 0, 3), forms[2])] == [0, 6, -6]
    assert gains_for_line(1, 0) == [1, F(1, 4), F(1, 4)]
    for lines in (((1, 0), (0, 1)), axes):
        by_task = zip(*(gains_for_line(*line) for line in lines))
        assert [sum(g)/len(lines) for g in by_task] == [F(1, 2)]*3
    print("single line witness 1/4, orthogonal pair and three fixed rows 1/2")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check_cells()
    check_budget()
    check_lines()
