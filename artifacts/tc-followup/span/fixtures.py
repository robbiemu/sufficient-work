"""Small exact examples and deliberately perturbed observations."""

from fractions import Fraction as F
import json
from pathlib import Path

from diagnostic import DEFAULT_TOLERANCE as EPS, dot, prepare, root_bound


IDENTITY = [[F(i == j) for j in range(4)] for i in range(4)]
FIRST, NEXT = frozenset(range(16)), frozenset(range(16, 32))


def example(c):
    rows = [(c, 1, 0, 0)]*16 + [(c, -1, 0, 0)]*16 + [(-c, 0, 0, 0)]*32
    return rows, [dot(row, row) for row in rows]


def exact_moments(rows, head, full):
    vectors = [[64*sum(rows[i][j] for i in s)-len(s)*sum(row[j] for row in rows)
                for j in range(4)] for s in (head, full)]
    a, b = vectors
    unit = (64*len(head))**2
    return tuple(F(t, unit) for t in (dot(a, a), dot(b, b), dot(a, b)))


def truth(rows, head, full):
    x, y, z = exact_moments(rows, head, full)
    return x > 0 and y > 0 and z > 0 and 25*z*z > 16*x*y


def thresholds():
    for c, residual in ((3, False), (4, True)):
        d, n = example(c)
        for scale in (F(1), F(1, 2**400)):
            panel = prepare([[v*scale for v in r] for r in d], [v*scale for v in n],
                            [[v*scale for v in r] for r in IDENTITY], 0)
            assert panel.feasible
            assert panel.check(FIRST, NEXT) == dict(single_raw=False, span_raw=False, span_residual=residual)
            assert all(panel.check(FIRST, FIRST).values())
        assert truth(d, FIRST, NEXT) == residual
    print("cosine 4/5 at equality abstains and cosine 15/17 passes only the residual test")
    print("both decisions agree after rescaling all moments by 2^-400")


def perturbations():
    sets = (FIRST, NEXT, frozenset(range(32, 48)), frozenset(range(0, 64, 4)),
            FIRST - {0} | {16}, NEXT - {16} | {0})
    trials = releases = bad = 0
    for c in (0, 1, 3, 4, 8):
        actual, squares = example(c)
        n = [F(x)*(1 + (-1)**i*EPS/4) for i, x in enumerate(squares)]
        d = [[F(x) + ((-1)**(i+j)*EPS/4 if n[i] else 0) for j, x in enumerate(row)]
             for i, row in enumerate(actual)]
        # The antisymmetric term cancels when forming the public Gram.
        gram = [[x + (-1)**(i+j)*EPS/4 + (i-j)*EPS/32 for j, x in enumerate(row)]
                for i, row in enumerate(IDENTITY)]
        h = [[(gram[i][j]+gram[j][i])/2 for j in range(4)] for i in range(4)]
        assert all(abs(exact-observed) <= EPS*observed for exact, observed in zip(squares, n))
        assert all((actual[i][j]-d[i][j])**2 <= EPS**2*n[i]*h[j][j]
                   for i in range(64) for j in range(4))
        assert all((IDENTITY[i][j]-h[i][j])**2 <= EPS**2*h[i][i]*h[j][j]
                   for i in range(4) for j in range(4))
        panel = prepare(d, n, gram)
        assert panel.feasible
        for a in sets:
            for b in sets:
                tests, good = panel.check(a, b, with_bounds=True), truth(actual, a, b)
                x, y, z = exact_moments(actual, a, b)
                bounds = tests["squared_bounds"]
                assert 0 <= bounds["sum_single_lower"] <= bounds["sum_span_lower"] <= x+y+2*z
                assert x+y-2*z <= min(bounds["difference_raw_upper"], bounds["difference_residual_upper"])
                assert not tests["single_raw"] or tests["span_raw"]
                assert not tests["span_raw"] or tests["span_residual"]
                assert not tests["span_residual"] or good
                trials += 1
                releases += tests["span_residual"]
                bad += not good
    assert 0 < releases < trials and bad > 0
    print("perturbed feasible observations, requests, strict-target failures, approvals", trials, bad, releases)


def boundaries():
    empty = [[0]*4 for _ in range(64)]
    zero = prepare(empty, [0]*64, IDENTITY, 0)
    assert zero.feasible and not any(zero.check(FIRST, FIRST).values())
    singular = [[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0]]
    assert prepare(empty, [0]*64, singular, 0).feasible
    # Give the two identical true queries norm^2 = dot = 1+EPS. This obeys
    # the box. Correcting only the diagonal leaves an indefinite matrix.
    g = [list(row) for row in singular]
    g[0][1] = g[1][0] = 1 + 3*EPS/2
    insufficient = prepare(empty, [0]*64, g)
    assert not insufficient.feasible and not any(insufficient.check(FIRST, NEXT).values())
    for a, b in (([0, 0], [1, 2]), ([64], [0]), ([0], [1, 2]), ([], [])):
        try:
            zero.check(a, b)
        except ValueError:
            continue
        raise AssertionError("invalid selections accepted")
    for x in (F(0), F(2), F(25, 9), F(1, 2**503), F(2**403)):
        assert root_bound(x, upper=False)**2 <= x <= root_bound(x, upper=True)**2
    print("zero updates, singular query Grams, insufficient feasibility witness, invalid sets and roots checked")


def cardinalities_and_ties():
    from replay import ray

    rows = [[i % 5 - 2, i % 7 - 3, i % 9 - 4, i % 3 - 1] for i in range(64)]
    panel = prepare(rows, [dot(r, r) for r in rows], IDENTITY, 0)
    for k in (1, 2, 15, 31, 32, 33, 63):
        a, b = set(range(k)), {(i+13) % 64 for i in range(k)}
        x, y, z = exact_moments(rows, a, b)
        bounds = panel.check(a, b, with_bounds=True)["squared_bounds"]
        assert bounds["sum_span_lower"] == x+y+2*z
        assert bounds["difference_residual_upper"] == x+y-2*z
    table = [[0]*4, [-1, 2, 2, 1], [1, -2, -2, -1]] + [[10]*4]*15 + [[-10]*4]*46
    path = ray([table, table], 0)
    assert [(t, side, min(pair[0])) for t, side, pair in path] == [
        (0, False, 1), (F(1, 2), False, 0), (F(1, 2), True, 2)]
    print("exact squared bounds at seven selection sizes and an isolated three-way cutoff tie checked")


def archive_obstruction():
    root = Path(__file__).resolve().parents[2] / "tc-overnight/t"
    r = json.loads((root / "four/four-14.json").read_bytes())
    p = json.loads((root / "panels/final-14.json").read_bytes())
    n = [F(row[0]) for row in p["full"]["rows"]]
    d = [list(map(F, row[1:])) for row in r["dots"]["full"]]
    g = r["query_grams"]["full"]["four"]
    h = [[(F(g[i][j])+F(g[j][i]))/2 for j in range(4)] for i in range(4)]
    # Row 2 and query 2 would be the same vector. Their products with query 0 differ.
    assert n[2] == d[2][2] == h[2][2] and d[2][0]-h[2][0] == F(1, 2**40)
    assert not prepare(d, n, g, 0).feasible and prepare(d, n, g).feasible
    print("subject 14 row 2 contradicts a zero-error Gram by exactly 2^-40")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    thresholds()
    perturbations()
    boundaries()
    cardinalities_and_ties()
    archive_obstruction()
