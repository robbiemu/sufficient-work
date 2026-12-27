"""Strict 64-row witness with the same raw head, logits and all but one full row."""
from fractions import Fraction as F
from itertools import combinations

ROWS = [(F(1), F(0), F(i, 1024)) for i in (*range(1, 15), -105)]
ROWS += [(F(3, 4), F(1, 4), F(1, 4)), (F(1), F(), F(1, 2))]
ROWS += [(F(1), F(), s*(F(3, 4)+F(j+23*(s<0), 1024)))
         for j in range(1, 24) for s in (-1, 1)]
ROWS += [(F(1), F(), 1+F(529, 1024))]
QUERY = (F(1), F(), F())
assert len(ROWS) == len(set(ROWS)) == 64
assert sum(r[2] for r in ROWS) == F(7, 4)


def gradient(row, t):
    u, z, y = row
    a, b = F(t), F(1, t)
    hidden = (u+a*b*z, y)
    # Scalar readout w=(1,0). Half squared error against label zero.
    output = hidden[0]
    assert output == 1
    return tuple(output*v for v in (*hidden, b*z, a*z))


def order(g):
    # Query is (1,0,0,0) in both cases, all numerators are one.
    denominators = [sum(y*y for y in v) for v in g]
    assert len(set(denominators)) == len(g)
    return sorted(range(64), key=denominators.__getitem__)


def centered(g, order):
    return tuple(sum(col[i] for i in order[:16])/16-sum(col)/64 for col in zip(*g))


def main():
    previous = None
    for t in (1, 2):
        assert gradient(QUERY, t) == (1, 0, 0, 0)
        g = [gradient(r, t) for r in ROWS]
        h = [r[:2] for r in g]
        if previous:
            assert h == [v[:2] for v in previous]
            assert [i for i in range(64) if previous[i] != g[i]] == [15]
        a, b = order(h), order(g)
        m = sum(b.index(i) > b.index(j) for i, j in combinations(a, 2))
        assert m == t-1
        assert a[:16] == list(range(16))
        assert b[:16] == list(range(15))+[14+t]
        x, y = centered(g, a), centered(g, b)
        assert any(y) and x == tuple((1 if t == 1 else -3)*v for v in y)
        print(t, "inversions", m, "tau", 1-F(m, 1008), "overlap", len(set(a[:16]) & set(b[:16])),
              "centered cosine", 1 if t == 1 else -1)
        print("S", *x, "F", *y)
        previous = g


if __name__ == "__main__":
    main()
