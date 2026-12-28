"""Small independent checks for the pointwise top-set price. No saved panels."""
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations_with_replacement, product
from pathlib import Path

source = Path(__file__).resolve().parents[2] / "set-price" / "check.py"
spec = spec_from_file_location("set_price", source)
decoder = module_from_spec(spec)
spec.loader.exec_module(decoder)

IDS = range(4)
SUBSETS = range(16)
# Each entry gives lower, upper, open flags, realized score and legal alternatives.
# The two {0, 4} laws have no intermediate points.
ROWS = (
    (0, 0, False, False, 0, (0,)),
    (4, 4, False, False, 4, (4,)),
    (0, 4, False, False, 0, (0, 4)),
    (0, 4, False, False, 4, (0, 4)),
    (0, 4, True, False, 4, (1, 4)),
    (0, 4, False, True, 0, (0, 3)),
    (0, 4, True, True, 2, (1, 2, 3)),
    (4, 8, True, True, 6, (5, 6, 7)),
    (-4, 0, False, True, -2, (-4, -2, -1)),
)
PRICES = ((1, 1, 1, 1), (0, 2, 5, 3), (5, 1, 2, 3))


def mask(rows):
    return sum(1 << i for i in rows)


def paid(mask_id, prices):
    return sum(prices[i] for i in IDS if mask_id & (1 << i))


def outcomes(rows):
    """Group every changed winner set by its changed row support."""
    base = tuple(r[4] for r in rows)

    def sets(values):
        order = sorted(IDS, key=lambda i: (-values[i], i))
        return [mask(order[:k]) for k in (1, 2, 3)]

    reference = sets(base)
    bad = [set(), set(), set()]
    count = 0
    for values in product(*(r[5] for r in rows)):
        change = mask(i for i in IDS if base[i] != values[i])
        for j, group in enumerate(sets(values)):
            if group != reference[j]:
                bad[j].add(change)
        count += 1
    return zip(reference, bad), count


def key_lists(rows):
    return ([(r[0], int(r[2]), -i) for i, r in enumerate(rows)],
            [(r[4], 0, -i) for i, r in enumerate(rows)],
            [(r[1], -int(r[3]), -i) for i, r in enumerate(rows)])


def audit_cut(L, S, U, winners, bad):
    inside = {i for i in IDS if winners & (1 << i)}
    outside = set(IDS) - inside
    forced = {i for i in inside if any(L[i] < S[j] for j in outside)}
    forced.update(j for j in outside if any(U[j] > S[i] for i in inside))
    supports = {1 << i for i in forced}
    supports.update(mask((i, j)) for i in inside - forced for j in outside - forced
                    if L[i] < U[j])
    minimal = {d for d in bad if not any(e != d and e & d == e for e in bad)}
    assert minimal == supports
    certs = {q for q in SUBSETS if all(q & d for d in bad)}
    thresholds = set()
    for t in {a[i] for a in (L, S) for i in inside}:
        if max(S[j] for j in outside) < t <= min(S[i] for i in inside):
            thresholds.add(mask(i for i in inside if L[i] < t) |
                           mask(j for j in outside if U[j] >= t))
    assert {q for q in SUBSETS if any(q & p == p for p in thresholds)} == certs
    return inside, certs


def adaptive(L, S, U, inside, certs, prices):
    """Accumulate residual charges, testing all certificates on each step."""
    remain = list(prices)
    tight = {i for i in IDS if not remain[i]}
    dual = 0
    while True:
        low = [S[i] if i in tight else L[i] for i in IDS]
        high = [S[i] if i in tight else U[i] for i in IDS]
        order = sorted(IDS, key=low.__getitem__, reverse=True)
        k = len(inside)
        i, j = order[k-1], max(order[k:], key=high.__getitem__)
        if low[i] > high[j]:
            assert set(order[:k]) == inside and mask(tight) in certs
            cost = sum(prices[a] for a in tight)
            assert cost <= 2*dual
            return cost, dual
        group = {i, j} - tight
        support = mask(group)
        assert group and all(q & support for q in certs)
        step = min(remain[a] for a in group)
        dual += step
        for a in group:
            remain[a] -= step
            if not remain[a]:
                tight.add(a)


def source_check(L, S, U, inside, certs, prices, optimum, cost):
    """Run the unmodified 64-row routines on exact lexicographic endpoints."""
    stop = 4 + 16 - len(inside)
    fixed = [(12 if i < stop else -12, 0, -i) for i in range(4, 64)]
    lo, actual, hi = [a + fixed for a in (L, S, U)]
    F = inside | set(range(4, stop))
    weights = [Fraction(p, 3) for p in prices] + [1]*60
    required = decoder.cover(lo, actual, actual, hi, F, weights)
    assert mask(required) in certs and sum(weights[i] for i in required) == Fraction(optimum, 3)
    pack = decoder.packing(lo, actual, actual, hi, F, weights)
    assert sum(w for _, _, w in pack) == Fraction(optimum, 3)
    for i in range(64):
        assert sum(w for a, b, w in pack if i in (a, b)) <= weights[i]
    for a, b, w in pack:
        if w:
            support = mask(i for i in (a, b) if i is not None)
            assert all(q & support for q in certs)
    if prices == PRICES[0]:
        path, result = decoder.paired(lo, actual, actual, hi)
        assert result == sorted(F) and len(path) == cost


def exhaustive():
    states = cuts = completions = samples = 0
    sharp = False
    tables = [[paid(q, prices) for q in SUBSETS] for prices in PRICES]
    for rows in product(ROWS, repeat=4):
        states += 1
        L, S, U = key_lists(rows)
        results, count = outcomes(rows)
        completions += count
        for winners, bad in results:
            cuts += 1
            inside, certs = audit_cut(L, S, U, winners, bad)
            for prices, table in zip(PRICES, tables):
                opt = min(table[q] for q in certs)
                cost, dual = adaptive(L, S, U, inside, certs, prices)
                assert dual <= opt <= cost <= 2*opt
                sharp |= prices == PRICES[0] and 0 < cost == 2*opt
                if cuts % 53 == 1:
                    source_check(L, S, U, inside, certs, prices, opt, cost)
                    samples += 1
    assert sharp
    print(states, "panels,", completions, "legal draws,", cuts, "cuts,",
          cuts*len(PRICES), "adaptive paths,", samples, "padded cover and pack checks")


def binary():
    # One forced ID and one pair. Every refusal pays for all four rows.
    rows = (ROWS[3], (-4, 8, False, False, 6, (-4, 6, 8)),
            ROWS[2], (-2, -2, False, False, -2, (-2,)))
    _, bad = list(outcomes(rows)[0])[1]
    assert {2, 5} <= bad and all(d & 2 or d & 5 == 5 for d in bad)
    prices = (3, 2, 1, 4)
    best = [100]*5
    for law in combinations_with_replacement(SUBSETS, 4):
        risk = max(sum(q & d == 0 for q in law) for d in bad)
        best[risk] = min(best[risk], sum(paid(q, prices) for q in law))
    assert [min(best[:i+1]) for i in range(5)] == [12, 9, 6, 3, 0]
    print("Four equally likely seeds, binary minimum costs", *(Fraction(z, 4) for z in best))


def sign(x):
    return (x > 0) - (x < 0)


def radical_sign(x, y, n):
    """Sign of x + y sqrt(n)."""
    if x*y >= 0:
        return sign(x) or sign(y*n)
    return sign(x)*sign(x*x - y*y*n)


def peaks():
    """Compare directed bounds with the exact fixed, free and capped peaks."""
    checked = 0
    for a, d, vv in product(range(-12, 13), range(1, 6), range(1, 6)):
        for mode, r in [('free', None), ('cap', d)] + [('fixed', i) for i in range(1, 7)]:
            lo, hi = decoder.peak(a, d, vv, mode, r)
            if mode == 'free' or (mode == 'cap' and a > 0 and vv*d <= a*a):
                # Squared free maximum, including a nonpositive visible dot.
                num = vv*d + max(a, 0)**2
                assert 0 <= lo and lo*lo*d <= num <= hi*hi*d
            else:
                n = vv*r
                s = radical_sign(a, 1, n)
                for bound, direction in ((lo, 1), (hi, -1)):
                    if s == sign(bound):
                        delta = radical_sign(a*a + n - bound*bound*(d+r), 2*a, n)
                        assert direction*s*delta >= 0
                    else:
                        assert direction*(s-sign(bound)) > 0
            checked += 1
    print(checked, "directed peak enclosures")


def tick_boundary():
    # One-dimensional visible and hidden blocks, expressed in score-tick units.
    for sign in (1, -1):
        vectors = [(h, 1) for h in range(10, 25)] + [(1, sign), (1, -2*sign)]
        vectors += [(-h, 1) for h in range(10, 57)] + [(8, 1)]
        visible = [[x*y for y, _ in vectors] for x, _ in vectors]
        full = [[x*y + u*v for y, v in vectors] for x, u in vectors]
        assert sorted(decoder.sweep.order(full, 1)[:16]) == list(range(16))
        lo, _, al, ah, _, hi = decoder.bounds(visible, full, 1, "fixed")
        assert (lo[15], hi[16]) == (4, 5)
        assert 49*5 > 100*2  # exact minimum of row 15 beats maximum of row 16
        if sign == 1:
            path, found = decoder.paired(lo, al, ah, hi)
            assert path == [15, 16] and found == list(range(16))
        else:
            assert (al[15], ah[16]) == (4, 5)
            try:
                decoder.paired(lo, al, ah, hi)
            except AssertionError as e:
                frame = e.__traceback__.tb_next
                assert frame.tb_frame.f_code is decoder.paired.__code__
                assert frame.tb_frame.f_locals["unseen"] == []
            else:
                raise AssertionError("expected an unresolved paid cut")
    print("Two strict cuts with exact price zero. Rounded paths paid two or stopped at assert unseen.")


if __name__ == "__main__":
    assert __debug__
    exhaustive()
    binary()
    peaks()
    tick_boundary()
