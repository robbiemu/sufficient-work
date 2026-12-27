"""Invert the local moment equations and integrate edge choices on five gates."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod


def subsets(items):
    for size in range(len(items), -1, -1):
        for indices in combinations(items, size):
            yield frozenset(indices)


def local():
    ab, cd = {0, 1}, {2, 3}
    allowed = [w for w in subsets(range(4)) if (ab <= w) == (cd <= w)]
    assert len(allowed) == 10
    grid = [F(1, 16), F(1, 8), F(1, 4), F(1, 3), F(17, 50), F(1)]
    count = 0
    for ps in product(grid, repeat=4):
        # AB success identifies the only allowed word of size above two.
        mass = {}
        for w in allowed:
            wanted = prod(ps[i] for i in (ab if len(w) == 4 else w))
            mass[w] = wanted - sum(v for u, v in mass.items() if w < u)
        feasible = min(mass.values()) >= 0 and mass[allowed[0]] == ps[2]*ps[3]
        if feasible:
            for event in subsets(range(4)):
                if len(event) <= 2:
                    assert sum(v for w, v in mass.items() if event <= w) == prod(ps[i] for i in event)
        assert feasible == (len(set(ps)) == 1 and (ps[0] <= F(1, 3) or ps[0] == 1))
        count += feasible
    print("positive quadruples", len(grid)**4, "feasible", count)


def global_check():
    # n = 6, b = 1/16. One four-way choice per gate and one trit per edge.
    n, p = 6, F(1, 4)
    gates = range(n-1)
    edges = list(combinations(gates, 2))
    private = [(i, j, v) for i, j in edges for v in (i, j)]
    fields = list(gates) + private
    states = []
    for bits in product(range(2), repeat=n-1):
        trials = {}
        for i, j in edges:
            a, b = bits[i], bits[j]
            choices = [(1, 0), (0, 1), (0, 0)] if a+b == 0 else [(a*b, a*b)]*3
            assert all(a*x == b*y for x, y in choices)
            trials[i, j] = choices
        states.append((bits, trials, 3**bits.count(0)))

    def moment(event):
        selected = {v for v in event if v in gates}
        touched = {(i, j) for i, j, v in private if (i, j, v) in event}
        count = 0
        for bits, trials, weight in states:
            if all(bits[v] for v in selected):
                for i, j in touched:
                    weight *= sum((x or (i, j, i) not in event) and (y or (i, j, j) not in event)
                                  for x, y in trials[i, j])
                count += weight
        return F(count, 4**len(gates) * 3**len(touched))

    for size in (1, 2):
        for event in combinations(fields, size):
            assert moment(event) == p**size
    for v in gates:
        row = [e for e in private if e[-1] == v]
        for event in subsets(row):
            assert moment(event) == p**len(event)
    cross = moment([0, 1, (0, 1, 0)])
    triangle = moment([(0, 1, 0), (1, 2, 1), (0, 2, 2)])
    assert cross == p*p and triangle == 2*p**3
    print("coupled fields", len(fields), "pairs", comb(len(fields), 2),
          "row moments", len(gates)*2**len(row))
    print("mixed triple", cross, "private triangle", triangle, "independent triple", p**3)


if __name__ == "__main__":
    assert __debug__
    local()
    global_check()
