"""Small checks for the shared-factor note. Standard library, no data files."""
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, pi, sqrt


def lower_frontier(points):
    """Lower-left vertices as (D2, D1), dropping horizontal/vertical tails."""
    chain = []
    for x, y in sorted(set(points)):
        if chain and y >= chain[-1][1]:
            continue
        while len(chain) >= 2:
            a, b = chain[-2]
            c, d = chain[-1]
            if (c - a) * (y - d) > (d - b) * (x - c):
                break
            chain.pop()
        chain.append((x, y))
    return chain


def check_hinges():
    # Event states in order 11,10,01,00. Enumerate allocations directly.
    cases = 0
    for total in range(1, 10):
        for a, b, c in product(range(total + 1), repeat=3):
            d = total - a - b - c
            if d < 0:
                continue
            caps = (a, b, c, d)
            allocation = [set() for _ in range(total + 1)]
            for z in product(*(range(cap + 1) for cap in caps)):
                p = sum(z)
                allocation[p].add((min(p, a + b) - z[0] - z[1],
                                   min(p, a + c) - z[0] - z[2]))
            for p, costs in enumerate(allocation):
                loss = max(0, min(p, a + b) + min(p, a + c) - p - a)
                assert min(x + y for x, y in costs) == loss
                assert all((x, loss - x) in costs for x in range(loss + 1))
                cases += 1
    print(f"Exact binary-row splits on {cases} integer marginal tables")


def check_clipping_and_modulo():
    # Compute the unrounded target and every pair of complementary decoded
    # words directly. Complement symmetrization preserves pair probabilities
    # for fair marginals. This calculation does not use the hinge formula.
    half, quarter = Q(1, 2), Q(1, 4)
    inputs = [(1 + t, Q(1)) for t in
              (Q(0), Q(1, 8), quarter, quarter + Q(1, 1000), Q(1, 3),
               half, Q(3, 4), Q(1), Q(2))]
    inputs.append((Q(2), Q((2 + 1) % 3 - 1)))
    for s, endpoint in inputs:
        delta = s - endpoint
        def risk(u):
            a, b, c, v, w = u
            left = ((a, -endpoint, -endpoint), (b, 0, endpoint), (c, endpoint, 0))
            source = ((half, -s, -s), (half, 0, s), (half, s, 0))
            def loss(t, bit):
                return sum((row[0] * bit + row[t] - (real[0] * half + real[t]))**2
                           for row, real in zip(left, source))
            return loss(2, w), loss(1, v)

        points = []
        for suffix in product((0, 1), repeat=4):
            u = (0,) + suffix
            a, b = risk(u)
            c, d = risk(tuple(1 - x for x in u))
            points.append(((a + c) / 2, (b + d) / 2))
        vertices = lower_frontier(points)
        if delta <= quarter:
            base = 2 * delta**2 + Q(3, 16)
            expected = [(base, base)]
        else:
            base = 2 * delta**2 - delta + Q(7, 16)
            low = min(quarter, delta - quarter)
            expected = [(base, base + delta), (base + low, base + low),
                        (base + delta, base)]
            if delta == half:
                expected.pop(1)
        assert vertices == expected, (s, endpoint, vertices, expected)
        print(f"s={s}, decoded +s={endpoint}, exact base={base}, "
              + "vertices above base (D2,D1) "
              + " ".join(f"({x-base},{y-base})" for x, y in vertices))


def check_helly(a, b):
    # Uniform states, exact adjacent marginals for every coefficient.
    alpha, beta = Q(1, a), Q(1, b)
    inner = list(product(range(a - 1), range(b - 1)))
    d = len(inner)
    h = alpha * beta / (4 * d)
    desired = [({i}, {j}) for i, j in inner]
    desired.append(({a - 1}, set(range(b - 1))))
    p = [alpha * beta + h] * d + [alpha * (1 - beta) - (d - Q(1, 2)) * h]
    p0 = [alpha * beta + h] * d + [alpha * (1 - beta) - d * h]
    assert sum(p) - sum(p0) == h / 2
    # Explicit task word matrices have v_t(z)_i = indicator(z outside E_it).
    words = [[[int(z not in row[t]) for row in desired] for z in range(n)]
             for t, n in enumerate((a, b))]
    true = [[p[i] * sum(v[i] for v in task) / len(task) for i in range(d + 1)]
            for task in words]
    costs = [[1 - 2 * v for v in task] for task in true]
    assert all(Q(0) < v <= 1 for task in costs for v in task)

    def witness(failed, loss):
        gamma = [[alpha * beta for _ in range(b)] for _ in range(a)]
        for row, (i, j) in enumerate(inner):
            extra = h - (loss if row == failed else 0)
            gamma[i][j] += extra
            gamma[i][-1] -= extra
            gamma[-1][j] -= extra
            gamma[-1][-1] += extra
        assert all(v >= 0 for row in gamma for v in row)
        assert all(sum(row) == alpha for row in gamma)
        assert all(sum(col) == beta for col in zip(*gamma))
        both = [sum(gamma[i][j] for i, j in product(e, f)) for e, f in desired]
        assert all(v >= u for k, (v, u) in enumerate(zip(both, p)) if k != failed)
        assert both[failed] == p[failed] - loss
        return gamma

    for k in range(d + 1):
        witness(k, h / 2)
    endpoint = []
    for paid in range(2):
        failed = min(range(d + 1), key=costs[paid].__getitem__)
        gamma = witness(failed, h / 2)
        expected = [Q(0), Q(0)]
        for i in range(d + 1):
            # Greedily protect the other task first. Evaluate true square
            # losses from both decoded alternatives in each state.
            states = list(product(range(a), range(b)))
            states.sort(key=lambda s: (words[1-paid][s[1-paid]][i],
                                       words[paid][s[paid]][i]))
            left = p[i]
            for s in states:
                prob = gamma[s[0]][s[1]]
                on = min(left, prob)
                left -= on
                for t in range(2):
                    c = true[t][i]
                    expected[t] += on * (words[t][s[t]][i] - c)**2 + (prob - on) * c**2
            assert left == 0
        excess = [expected[t] - sum(c*c for c in true[t]) for t in range(2)]
        assert excess[1-paid] == 0
        assert excess[paid] == min(costs[paid]) * h / 2
        endpoint.append(excess[paid])
    print(f"Exact tight row count for task sizes {a}x{b}: {d+1}, "
          + f"one-task excesses ({endpoint[0]},{endpoint[1]})")


def check_axes():
    # Floating smoke check, separate from all exact-rational checks.
    # For each left angle, rotate the two rows explicitly. Compare their
    # optimal right orientation with a mesh and verify monotonicity.
    cases = 0
    for a, b in [(1, 0), (1, 1), (1, .1), (.75, .5), (1, .999)]:
        previous = 0
        for i in range(41):
            x = i * pi / 160
            c, s = cos(x), sin(x)
            u, v = (a*c, -b*s), (a*s, b*c)
            radius = sqrt(u[0]*u[0] + u[1]*u[1])
            formula = radius + (a*b + (a*a-b*b)*s*c) / radius
            assert formula >= previous - 1e-12
            previous = formula
            def norm(p, q):
                return sum(abs(z[0]*p + z[1]*q) + abs(-z[0]*q + z[1]*p)
                           for z in (u, v))
            assert abs(norm(u[0]/radius, u[1]/radius) - formula) < 1e-12
            assert min(norm(cos(j*pi/400), sin(j*pi/400)) for j in range(200)) >= formula - 1e-12
            cases += 1
    print(f"Floating axes smoke check on {cases} left angles, 200 right angles each")


if __name__ == "__main__":
    check_hinges()
    check_clipping_and_modulo()
    for sizes in [(2, 2), (2, 3), (3, 3), (4, 5)]:
        check_helly(*sizes)
    check_axes()
