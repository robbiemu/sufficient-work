"""Hindsight exact set price for a fixed integer query, including a zero tail."""
from fractions import Fraction


def up(dot, square, rem, i, side, full):
    """Greatest attainable key, or a strict supremum. A zero dot can be exact."""
    a = side*dot
    if full or rem == a == 0:
        return Fraction(a*abs(a), square), 0, -side*i
    return rem + Fraction(max(a, 0)**2, square), 0 if a > 0 else -1, -side*i


def track(query, row, i):
    assert len(row) == len(query) >= 2 and row[0] != 0
    rem = sum(a*a for a in query)
    assert rem > 0
    dot = square = 0
    result = []
    for j, (q, x) in enumerate(zip(query, row)):
        dot += x*q
        square += x*x
        rem -= q*q
        args = dot, square, rem, i
        hi = up(*args, 1, j == len(query)-1)
        lo = tuple(-z for z in up(*args, -1, j == len(query)-1))
        assert lo <= hi
        if j:
            assert result[-1][0] <= lo <= hi <= result[-1][1]
        result.append((lo, hi))
    return result


def certificates(query, rows, k, prices):
    """The full inputs are for comparison with the least sufficient transcript."""
    n = len(rows)
    assert 0 < k < n and len(prices) == len(query) and prices[0] == 0
    assert prices == sorted(prices)
    paths = [track(query, row, i) for i, row in enumerate(rows)]
    order = sorted(range(n), key=lambda i: paths[i][-1][0], reverse=True)
    win, out = order[:k], order[k:]
    w, o = paths[win[-1]][-1][0], paths[out[0]][-1][0]
    stop = max(j for j, z in enumerate(query) if z)
    plus = k*prices[-1]+sum(prices[next(j for j, (_, v) in enumerate(paths[i])
                                       if v < w)] for i in out)
    minus = len(out)*prices[-1]+sum(prices[next(j for j, (v, _) in enumerate(paths[i])
                                                if v > o)] for i in win)
    menu = [plus, minus]
    if w[0] >= 0 >= o[0]:
        menu.append(n*prices[stop])
    return menu, order, paths


def odds(first, last, common):
    """16 of 64. first is cost to first query signal, last is total per row."""
    assert 0 <= first <= last and common >= 0 and common + last > 0
    if first == last:
        return Fraction(1), Fraction(1), None
    fixed = Fraction(64*first + common, last-first)
    r = 1 / ((48+fixed)*2/17 + (16+fixed)/32)
    return (64+fixed)/(48+fixed), 1+r, r*(48+fixed)*2/17
