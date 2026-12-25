"""Exact endpoint and compressed dynamic-programming certificates."""
from fractions import Fraction as Q


def check(g, l, n1, n2):
    # Rows with source 3/4 precede those with source 1/4.
    p = [Q(3, 4)] * g + [Q(1, 4)] * l
    m = len(p)
    r = (Q(1, 4), Q(3, 4))
    counts = (n1, n2)
    base = (Q(9*g+l, 256), Q(57*g+9*l, 256))
    a = Q(min(5*g, 7*l), 32)
    b = Q(min(g, 5*l), 32)
    lam = a/b
    h = 4*a

    def primal(second_min):
        # Four equiprobable outcomes. Each input column in a task uses
        # the specified bit, and each label has the required marginal.
        wx, ya, yb = [], [], []
        for t in range(4):
            y2 = int(t < 3)
            if second_min:
                y1 = int(t == (0 if 5*g <= 7*l else 3))
                high, low = y2, 1-y2
            elif g <= 5*l:
                y1 = int(t == 0)
                high, low = 1-y1, 1-y2
            else:
                y1 = 1-y2
                high, low = y2, int(t == 0)
            wx.append([high]*g + [low]*l)
            ya.append(y1)
            yb.append(y2)
        assert all(sum(col) == 4*pi for col, pi in zip(zip(*wx), p))
        assert sum(ya) == 1 and sum(yb) == 3
        risk = tuple(sum((x*y-pi*rt)**2 for u, y in zip(wx, v)
                         for x, pi in zip(u, p))/4 for v, rt in zip((ya, yb), r))
        if second_min:
            assert risk == (base[0]+a, base[1])
        else:
            assert risk == (base[0], base[1]+b)
        return wx

    wx = primal(True)
    primal(False)
    if (g, l) == (1, 1):
        assert len({sum(x*x for x in row) for row in wx}) == 1
        assert len({sum(x*pi for x, pi in zip(row, p)) for row in wx}) == 2
    if (g, l) == (1, 3):
        assert len({sum(x*x for x in row) for row in wx}) == 2
        assert len({sum(x*pi for x, pi in zip(row, p)) for row in wx}) == 1

    # State is (U^T U, 4 U^T A), normalized costs are per column.
    states = [{(0, 0)}]
    inc = [int(4*pi) for pi in p]
    for w in inc:
        states.append({(z+x, s+w*x) for z, s in states[-1] for x in (0, 1)})
    assert len(states[-1]) == (g+1)*(l+1)
    alpha = [h/g-lam/8]*g + [h/l]*l
    costs = {}
    for z, s in states[-1]:
        value = Q(0)
        for t, rt in enumerate(r):
            weight = (1 if t == 0 else lam) * Q(1, counts[t])
            beta = h/n1 if t == 0 else Q(0)
            const = sum(pi*pi for pi in p)*rt*rt
            best = min(weight*(const + z*v*v - 2*rt*Q(s, 4)*v) - beta*v
                       for v in (0, 1))
            value += counts[t]*best
        costs[z, s] = value
    for i in reversed(range(m)):
        costs = {(z, s): min(costs[z, s], costs[z+1, s+inc[i]]-alpha[i])
                 for z, s in states[i]}
    dual = costs[0, 0] + sum(ai*pi for ai, pi in zip(alpha, p)) + h*r[0]
    assert dual == base[0] + lam*base[1] + a
    print(f"({g},{l}), {n1}+{n2} columns: "
          + f"{len(states[-1])} terminal states for {2**m} weight words, "
          + f"extra per-column endpoints {a}, {b}, dual slope {lam}")


if __name__ == "__main__":
    for g, l in ((1, 1), (1, 3), (4, 1), (7, 1), (8, 5), (13, 8), (32, 32)):
        check(g, l, 3, 5)
