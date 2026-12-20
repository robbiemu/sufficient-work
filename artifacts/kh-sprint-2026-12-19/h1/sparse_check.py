"""Exact tests of the final-probe rules, using small full map lists."""

from itertools import product
from moore_check import subspaces, dot


def run(k, tau):
    G = range(1 << k)
    spaces = subspaces(k)

    def label(x, basis):
        return sum(dot(x, y) << i for i, y in enumerate(basis))

    count = [0, 0]
    for U, basis in spaces.items():
        r = len(basis)
        for E in product(G, repeat=min(tau, r)):
            if len({label(x, E) for x in U}) != 1 << len(E):
                continue
            if r <= tau:
                seen = set()
                for x in G:
                    y = 0
                    for row in E:
                        if dot(x, row):
                            y ^= row
                    seen.add((min(x ^ u for u in U), label(y, basis)))
                assert len(seen) == len(G)
                count[0] += 1
            else:
                rows = [x for x in G if not label(x, E)]
                assert len(rows) == len(G) >> tau
                assert len({min(x ^ u for u in U) for x in rows}) == len(G) >> r
                count[1] += 1
    print("K", k, "tau", tau, "surjective_graphs", count[0], "active_grids", count[1])


if __name__ == "__main__":
    run(4, 2)
    run(5, 1)
