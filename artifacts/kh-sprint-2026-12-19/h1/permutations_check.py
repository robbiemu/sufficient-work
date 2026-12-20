"""Finite exact checks for permutations.md. The asymptotic estimate is on paper."""

from collections import Counter, defaultdict
from itertools import permutations, product
from math import comb, factorial, isqrt
from moore_check import dot

K = 3
D = 1 << K
G = range(D)
# Original ramp scaled by D, with the first sign negative.
A = [-(D)] + [D + i for i in range(1, D)]


def chi(x, y):
    return 1 - 2 * dot(x, y)


def transcript(pi):
    result = []
    prior = 0
    for i in range(1, D):
        for t in (1, 2 if not prior else 4):
            prior = dot(t, pi[i])
            result.append((t, i, prior))
    return tuple(result)


def local_sets(history):
    sets = [{0}] + [set(G) for _ in G[1:]]
    for t, i, reply in history:
        sets[i] = {y for y in sets[i] if dot(t, y) == reply}
    return sets


def witnesses(matchings, allowed):
    """Independent integer costs, followed by one shared choice of duals."""
    potentials = [[0] * D for _ in G]
    slack = [{y: 0 for y in allowed[i]} for i in G]
    for t in G:
        cost = [[a * chi(t, y) for y in G] for a in A]

        def score(m):
            return sum(cost[i][m[i]] for i in G)

        best = max(matchings, key=score)
        # 2 ln(32)>6. Every compatible permutation passes with the same mask.
        assert max(abs(score(m)) for m in matchings) ** 2 < 6 * sum(a * a for a in A)
        v = [0] * D
        for _ in range(D - 1):
            prev = v[:]
            for i in G:
                for y in allowed[i]:
                    v[y] = max(v[y], prev[best[i]] + cost[i][y] - cost[i][best[i]])
        u = [cost[i][best[i]] - v[best[i]] for i in G]
        assert sum(u) + sum(v) == score(best)
        for i in G:
            for y in allowed[i]:
                error = u[i] + v[y] - cost[i][y]
                assert error >= 0
                slack[i][y] += error
            for z in G:
                potentials[i][z] += u[i] * chi(t, z)
        for m in matchings:
            assert sum(u[i] + v[m[i]] - cost[i][m[i]] for i in G) == score(best) - score(m)
    # All errors and Walsh coefficients now scaled by D^2.
    for ref in matchings:
        for i in G:
            for j in G:
                y = ref[j]
                if y in allowed[i]:
                    for z in G:
                        main = D * (A[i] - A[j]) * (z == y)
                        assert (
                            abs(potentials[i][z] - potentials[j][z] - main)
                            <= slack[i][y] + slack[j][y]
                        )
    return potentials, slack


def walk_code(matchings, allowed, tau):
    U, e = witnesses(matchings, allowed)
    pi = min(matchings, key=lambda m: max(e[i][m[i]] for i in G))
    routes = {m: tuple(pi.index(y) for y in m) for m in matchings}
    encodings = set()
    cutoff = 4 * K * K * tau
    flagged = 0
    good = [
        [j for j in G if pi[j] in allowed[i] and max(e[i][pi[j]], e[j][pi[j]]) <= tau] for i in G
    ]
    reachable = [[{i} for i in G]]
    for _ in range(K):
        reachable.append([set().union(*(reachable[-1][j] for j in good[i])) for i in G])
    for sequence in product(matchings, repeat=K):
        paths = [[i] for i in G]
        for m in sequence:
            for path in paths:
                path.append(routes[m][path[-1]])
        endpoints = tuple(path[-1] for path in paths)
        flags = []

        def choices(p, i, remaining):
            q = endpoints[p]
            far = [
                j for j in good[i] if D * abs(i - j) > cutoff and q in reachable[remaining - 1][j]
            ]
            assert len(far) <= 1
            assert all(abs(U[i][pi[j]] - U[q][pi[j]]) > 2 * K * tau for j in far)
            return far + [j for j in G if pi[j] in allowed[i] and D * abs(i - j) <= cutoff]

        for p, path in enumerate(paths):
            flags.append(all(max(e[i][pi[j]], e[j][pi[j]]) <= tau for i, j in zip(path, path[1:])))
            if not flags[-1]:
                flagged += 1
                continue
            for k, (i, j) in enumerate(zip(path, path[1:])):
                assert j in choices(p, i, K - k)
        codes = []
        current = list(G)
        for k in range(K):
            code = tuple(
                choices(p, i, K - k).index(paths[p][k + 1]) if flags[p] else paths[p][k + 1]
                for p, i in enumerate(current)
            )
            codes.append(code)
            # Decode this layer using only the headers, prior sites and the code.
            nxt = [
                choices(p, i, K - k)[code[p]] if flags[p] else code[p]
                for p, i in enumerate(current)
            ]
            assert sorted(nxt) == list(G)
            assert all(sequence[k][i] == pi[j] for i, j in zip(current, nxt))
            current = nxt
        assert tuple(current) == endpoints
        encodings.add((endpoints, tuple(flags), tuple(codes)))
    assert len(encodings) == len(matchings) ** K
    print(
        "matchings", len(matchings), "layer sequences", len(encodings), "raw walker flags", flagged
    )


def repeated_walk():
    # A separate nonvacuous far transition with a return. Local bound is 2.
    path = [0, 1, 2, 1, 3]
    a = [100, 2, 3, 150]
    U = [[0, 98, 0, 0], [0] * 4, [0] * 4, [0, 0, 0, 148]]
    for i, j in zip(path, path[1:]):
        assert max(abs(U[i][z] - U[j][z] - (a[i] - a[j]) * (j == z)) for z in range(4)) <= 2
    far = {j for i, j in zip(path, path[1:]) if abs(a[i] - a[j]) > 4 * 4**2}
    header = {z for z in range(4) if abs(U[0][z] - U[3][z]) > 2 * 4}
    assert far == header == {1, 3}


def branching():
    # Scaled local tolerance 2, length bound four. Include every legal edge.
    a = [1000, 1001, 1100, 1101, 1200, 1201, 1300, 1301]
    U = [[0] * 8 for _ in G]
    for t in (2, 3, 6, 7):
        U[t][2] = 100
    for t in (4, 5):
        U[t][4] = 200
    for t in (6, 7):
        U[t][6] = 200
    adj = [
        [j for j in G if all(abs(U[i][z] - U[j][z] - (a[i] - a[j]) * (z == j)) <= 2 for z in G)]
        for i in G
    ]
    choices = defaultdict(set)
    paths = [(i,) for i in G]
    total = far = returns = 0
    for _ in range(4):
        paths = [p + (j,) for p in paths for j in adj[p[-1]]]
        for p in paths:
            total += 1
            i, j, q = p[0], p[1], p[-1]
            if abs(a[i] - a[j]) > 64:
                far += 1
                returns += j in p[2:]
                assert abs(U[i][j] - U[q][j]) > 8
                choices[i, q].add(j)
    assert all(len(s) == 1 for s in choices.values())
    assert choices[0, 6] == {2} and choices[0, 5] == {4}
    print("synthetic walks", total, "far starts", far, "returns", returns)


def recover(pi):
    labels = [0] * D
    reads = 0
    for bit in range(K):
        for prefix in range(1 << bit):
            group = [i for i in G if labels[i] == prefix]
            ones = len(group) // 2
            last = group[-1]
            for i in group[:-1]:
                if i != 0:
                    reply = dot(1 << bit, pi[i])
                    reads += 1
                    labels[i] |= reply << bit
                    ones -= reply
            assert last != 0 and ones in (0, 1)
            labels[last] |= ones << bit
    assert tuple(labels) == pi and reads == D * K - D + 1 - K


def main():
    leaves = defaultdict(list)
    histogram = Counter()
    for tail in permutations(G[1:]):
        pi = (0,) + tail
        recover(pi)
        assert all(sum(A[i] * chi(t, pi[i]) for i in G) ** 2 < 6 * sum(a * a for a in A) for t in G)
        leaves[transcript(pi)].append(pi)
        histogram[sum(y & 1 for y in pi[2:5])] += 1
    assert all(
        histogram[j] * comb(7, 3) == factorial(7) * comb(4, j) * comb(3, 3 - j) for j in range(4)
    )
    rectangles = 0
    for history, matchings in leaves.items():
        allowed = local_sets(history)
        assignments = list(product(*allowed))
        rectangles += len(assignments)
        assert all(transcript(m) == history for m in assignments)
        assert sorted(m for m in assignments if len(set(m)) == D) == matchings
    assert rectangles <= D ** (D - 1)
    print(
        "leaves",
        len(leaves),
        "label assignments",
        rectangles,
        "dispersion",
        sorted(histogram.items()),
    )
    largest = max(leaves, key=lambda h: len(leaves[h]))
    # Floor of D^2 times the proof tolerance, then a tighter stress case.
    # The separate repeated_walk fixture exercises a far transition.
    for tau in (isqrt(isqrt(D**7)), 6):
        walk_code(leaves[largest], local_sets(largest), tau)
    repeated_walk()
    branching()


if __name__ == "__main__":
    main()
