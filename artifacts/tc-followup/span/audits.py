"""Additional retrospective checks on the archived numerical receipts."""

from fractions import Fraction as F
from functools import cache

from diagnostic import dot, matvec, psd_solver


def basis_comparator(sets, gram):
    """Express a centered 16-row mean using the eight acquired aggregate means, if possible."""
    sets = tuple(map(frozenset, sets))
    n = len(sets[0])
    assert sets[0] == set(range(n))
    weights = [len(s) for s in sets]
    incidence = [tuple(F(i in s) for s in sets) for i in range(n)]
    normal = [[F(len(s & t)) for t in sets] for s in sets]
    solve = psd_solver(normal)
    assert solve is not None
    g = [[(F(x) + F(gram[j][i]))/2 for j, x in enumerate(row)] for i, row in enumerate(gram)]
    # Members with the same membership pattern have equal coefficients in
    # every linear combination of the archived means.
    patterns = {}
    for i, row in enumerate(incidence):
        patterns.setdefault(row, set()).add(i)

    @cache
    def coefficients(target):
        if any(ids & target and not ids <= target for ids in patterns.values()):
            return None
        c = solve([len(s & target) for s in sets])
        if any(dot(pattern, c) != int(ids <= target) for pattern, ids in patterns.items()):
            return None
        # Indicators use sums. The stored Gram uses means. Subtract the pool.
        out = [x*size/len(target) for x, size in zip(c, weights)]
        out[0] -= 1
        return tuple(out)

    def compare(head, full):
        a, b = coefficients(head), coefficients(full)
        if a is None or b is None:
            return None
        return dot(a, matvec(g, a)), dot(b, matvec(g, b)), dot(a, matvec(g, b))

    return compare


def repeated_column(panel, receipt, e):
    """Compare the singleton and the first query of the batch in recorded units."""
    assert [q["gradient"]["count"] for q in receipt["queries"]] == [1, 4]
    g = F(receipt["query_grams"]["full"]["four"][0][0])
    single = F(receipt["query_grams"]["full"]["one"][0][0])
    relative = abs(g-single)/g
    score = []
    for i, (row, obs) in enumerate(zip(panel["full"]["rows"], receipt["dots"]["full"], strict=True)):
        n = F(row[0])
        diff = F(obs[1])-F(obs[0])
        score.append((diff**2/(n*g), i))
    worst_sq, worst_row = max(score)
    return dict(n=len(score), outside=sum(x > e*e for x, _ in score), max_squared=str(worst_sq),
                max_row=worst_row, gram_relative=str(relative), gram_outside=int(relative > e))
