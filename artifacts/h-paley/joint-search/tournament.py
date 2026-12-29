"""Small exhaustive checks for the maximum-outdegree proposal search."""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial
from random import Random

from separated import check


def assignments(n, domain, offer):
    """The caller supplies target lists by (source, source value, target)."""
    pairs = list(combinations(range(n), 2))

    def valid(x):
        return all(x[j] in offer[i, x[i], j] or x[i] in offer[j, x[j], i] for i, j in pairs)

    output = set()
    for x in range(n):
        others = [i for i in range(n) if i != x]
        for d in range(n//2, n):
            for S in combinations(others, d):
                R = [i for i in others if i not in S]
                for label in domain:
                    for values in product(*(offer[x, label, i] for i in S)):
                        fixed = dict(zip(S, values))
                        frequency = {y: Counter(w for i in S for w in offer[i, fixed[i], y])
                                     for y in R}
                        fixed[x] = label

                        def extend(t, weight):
                            if t == len(R):
                                result = tuple(fixed[i] for i in range(n))
                                if valid(result):
                                    output.add(result)
                                return
                            y = R[t]
                            for w, f in frequency[y].items():
                                new = f * weight
                                if new >= factorial(t+1):
                                    fixed[y] = w
                                    extend(t+1, new)
                        extend(0, 1)
    expected = {v for v in product(domain, repeat=n) if valid(v)}
    check(output == expected, "missed proposal assignment")
    return len(output)


def tournaments(n):
    """Check every maximum-degree root and all prefix orders on all tournaments."""
    pairs = list(combinations(range(n), 2))
    count = 0
    for mask in range(1 << len(pairs)):
        wins = [set() for _ in range(n)]
        for bit, (x, y) in enumerate(pairs):
            if mask >> bit & 1:
                x, y = y, x
            wins[x].add(y)
        d = max(map(len, wins))
        for x, S in enumerate(wins):
            if len(S) != d:
                continue
            R = set(range(n)) - S - {x}
            for order in permutations(R):
                weight = 1
                for t, y in enumerate(order, 1):
                    f = len(S - wins[y])
                    check(f >= 1 + len(R & wins[y]), "proposal frequency")
                    weight *= f
                    check(weight >= factorial(t), "prefix product")
                count += 1
    return count


def main():
    # A tight length-three prefix, just beyond the six-vertex enumeration.
    wins = [{(i+j) % 7 for j in (1, 2, 3)} for i in range(7)]
    check([len(wins[0] - wins[y]) for y in (4, 5, 6)] == [3, 2, 1],
          "cyclic seven-vertex prefix")
    rng = Random(16447)
    total = 0
    domain = range(3)
    for n in range(1, 7):
        for _ in range(12):
            offer = {(i, x, j): rng.sample(domain, rng.randrange(3))
                     for i, j in permutations(range(n), 2) for x in domain}
            total += assignments(n, domain, offer)
    print("assignment matches", total, "root and order checks", tournaments(6))


if __name__ == "__main__":
    main()
