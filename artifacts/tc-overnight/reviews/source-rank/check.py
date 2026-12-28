"""Independent finite checks for source-rank.md. Standard library, no file inputs."""
from fractions import Fraction as F
from itertools import product


def support_graphs():
    indices = range(3)
    edges = list(product(indices, repeat=2))
    failures = 0
    for mask in range(1 << len(edges)):
        graph = {edge for b, edge in enumerate(edges) if mask & (1 << b)}
        closed = True
        for start in indices:
            rows, cols = {start}, set()
            while True:
                cols.update(j for i, j in graph if i in rows)
                more = {i for i, j in graph if j in cols} - rows
                if not more:
                    break
                rows.update(more)
            closed &= set(product(rows, cols)) <= graph
        path = any((i, j) in graph and (i, l) in graph and (h, j) in graph
                   and (h, l) not in graph for i, h, j, l in product(indices, repeat=4))
        assert path == (not closed)
        failures += path
    assert failures == 384
    print(f"Of 512 three-by-three patterns, {failures} have a noncomplete component and an induced path.")


def stochastic_supports():
    # Exact first products (0, 2, 2) survive replacing every nonzero U by 1
    # and every nonzero V1 by 2. For exact second products normalize V2 to 1.
    bits = (0, 1)
    pairs = list(product(bits, repeat=2))
    supports = [{p for b, p in enumerate(pairs) if mask & (1 << b)}
                for mask in range(1, 16)]
    count1 = count2 = 0
    for cells in product(supports, repeat=3):
        if any(all(u[i] * v[j] == z for s, z in zip(cells, (0, 2, 2)) for i, j in s)
               for u in product(bits, repeat=2) for v in product((0, 2), repeat=2)):
            # Equal nonzero products sharing a row or column force equal weights.
            active = cells[1] | cells[2]
            assert len({i for i, j in active}) == 1 or len({j for i, j in active}) == 1
            count1 += 1
        if any(all(u[i] == z for s, z in zip(cells, (0, 0, 1)) for i, j in s)
               for u in product(bits, repeat=2)):
            assert {i for s in cells[:2] for i, j in s}.isdisjoint(i for i, j in cells[2])
            count2 += 1
    assert (count1, count2) == (112, 54)
    print(f"Of 3375 joint supports, {count1} permit exact first products and {count2} exact second products.")


def spectral_tie():
    # Private indices coincide across tasks. Each can be recovered from its Y alone.
    a, b = (F(3, 5), F(4, 5)), (F(4, 5), F(3, 5))
    labels, states = [{}, {}], []
    for i, j, s in product(range(2), range(2), (-1, 1)):
        noise = F(s, j + 2)
        values = [F(25, 12) * (i == j == t) + (t + 1) * noise for t in range(2)]
        for t, c in enumerate(values):
            assert labels[t].setdefault(c / (i + 1), j) == j
        states.append((i, j, (a[i] * b[j])**2 / 2, values))
    assert sum(p for i, j, p, c in states) == 1
    for t, i, j in product(range(2), repeat=3):
        moment = sum(p*c[t] for h, l, p, c in states if (h, l) == (i, j))
        assert moment / (a[i]*b[j]) == (i == j == t)
    energies = [sum(p*c[t]**2 for i, j, p, c in states) for t in range(2)]
    assert energies == [F(6, 5), F(9, 5)]
    # K_1(H1 + H2) = 1. Scaled directions d give U_i=d_i/a_i and V_tj=1{t=j}d_t/b_j.
    for d in [(0, 1), a, b, (1, 0)]:
        losses = [sum(p*(c[t] - d[i]/a[i] * (t == j) * d[t]/b[j])**2
                      for i, j, p, c in states) for t in range(2)]
        assert losses == [energies[t] - d[t]**2 for t in range(2)]
        assert sum(losses) == 2
        print(f"Nonuniform tie, d=({d[0]}, {d[1]}), L1={losses[0]}, L2={losses[1]}")


if __name__ == "__main__":
    support_graphs()
    stochastic_supports()
    spectral_tie()
