"""Exact controls for the simultaneous-slack padding lower bounds."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import subprocess
import sys


def norm1(v):
    return sum(map(abs, v))


def rotation(v, i, j, t):
    c = (1 - t * t) / (1 + t * t)
    s = 2 * t / (1 + t * t)
    out = list(v)
    out[i] = c * v[i] + s * v[j]
    out[j] = c * v[j] - s * v[i]
    return out


def incidence(n, i, j):
    return [int(h == i) - int(h == j) for h in range(n)]


def geometry():
    checks = 0
    for n in (5, 7, 9):
        edges = list(combinations(range(n), 2))
        for sign in (-1, 1):
            for denominator in (32768, 131072):
                # Compose overlapping turns, including a turn across the wrap.
                def turn(v):
                    for i in range(n):
                        t = F(sign * (-1) ** i, denominator)
                        v = rotation(v, i, (i + 1) % n, t)
                    return v

                squared = 0
                for i in range(n):
                    centered = [int(i == j) - F(1, n) for j in range(n)]
                    squared += sum((a - b) ** 2 for a, b in zip(turn(centered), centered))
                spill = gap = 0
                for i, j in edges:
                    rotated = turn(incidence(n, i, j))
                    assert rotated[i] > 0 and rotated[j] < 0
                    spill += sum(abs(x) for h, x in enumerate(rotated) if h not in (i, j))
                    gap += norm1(rotated) - 2
                assert spill - n * squared / 2 == gap
                assert (5 * n * n) ** 2 * squared <= 1
                assert (5 * n * spill) ** 2 >= squared > 0
                assert gap > 0 and (10 * n * gap) ** 2 >= squared
                checks += 1
    print("Local axis certificate", checks, "rational products of overlapping turns")

    n = 5
    edges = list(combinations(range(n), 2))
    m = len(edges) + n
    a, b = F(1, 2), F(1, 128)
    t = F(1, 1024)
    c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    assert a * s < b * c
    differences = []
    for task in (1, 2):
        change = 0
        for j, (i, h) in enumerate(edges):
            v = [F(0)] * m
            v[j] = a if task == 1 else F(j + 1, 16)
            if task == 1:
                v[len(edges) + i] = b
                v[len(edges) + h] = -b
            rotated = rotation(v, 0, len(edges), t)
            assert max(map(abs, rotated)) <= 1
            assert sum(x * x for x in rotated) == sum(x * x for x in v)
            change += norm1(rotated) - norm1(v)
        differences.append(change)
    first, second = differences
    assert first == (a + (n - 1) * b) * (c - 1) + ((n - 1) * b - a) * s < 0
    assert second == F(1, 16) * (c + s - 1) > 0
    print("Attained changes in the two losses", first, second)


def moment_controls():
    atoms = [z for z in product((0, 1), repeat=4) if sum(z) % 2 == 1]
    for h in (1, 2, 3):
        for indices in combinations(range(4), h):
            for assignments in product((0, 1), repeat=h):
                hits = sum(tuple(z[i] for i in indices) == assignments for z in atoms)
                assert F(hits, len(atoms)) == F(1, 2**h)
    product_sums = [a * b + c * d for a, b, c, d in atoms]
    mean = F(sum(product_sums), len(atoms))
    variance = sum((z - mean) ** 2 for z in product_sums) / len(atoms)
    assert variance == 2 * (F(1, 16) + F(1, 16)) == F(1, 4)
    independent = 2 * F(1, 4) * F(3, 4)
    assert independent == F(3, 8)
    print("Odd-parity variance", variance, "four-wise variance", independent)

    for i, j in product(range(33), repeat=2):
        u, v = F(i, 32), F(j, 32)
        p = u * v
        distance = min(p, 1 - p)
        projection = v * v * u * (1 - u) + u * u * v * (1 - v)
        assert projection == distance * (1 - distance) - u * (1 - u) * v * (1 - v)
        assert 4 * projection * projection >= distance**3

    for t in (2, 8, 32, 128):
        k = t * t
        p = F(1, k)
        projection = 2 * F(1, t) ** 3 * (1 - F(1, t))
        assert k * p == 1 and t * k * projection == 2 * (1 - F(1, t))
        assert k * p * (1 - p) == 1 - F(1, k)
    print("Projection inequalities", 33**2, "grid pairs and 4 positive-mass boundary tallies")


def private_support():
    n = 5
    edges = list(combinations(range(n), 2))
    cycle = [0] * len(edges)
    for e, coefficient in [((0, 1), 2), ((0, 2), -1), ((0, 3), -1),
                           ((1, 2), 1), ((1, 3), 1)]:
        cycle[edges.index(e)] = coefficient
    # An integer normal for the supplied failing hyperplane.
    ratios = [128 * (j + 2) for j in range(len(edges))]
    ratios[edges.index((1, 2))] = 127
    ratios[edges.index((1, 3))] = 125
    normal = [128 * x for x in cycle] + [-d * x for d, x in zip(ratios, cycle)]
    retained = [j for j, z in enumerate(cycle) if z]
    free = {j for j, z in enumerate(cycle) if not z}
    kappa = min(F(abs(normal[j]), abs(normal[j]) + max(abs(x) for i, x in enumerate(normal)
                                                      if i != j)) for j in retained)
    assert kappa == F(1, 5)

    def keep(entries):
        return tuple((j, x) for j, x in entries if x and j not in free)

    # One- and two-coordinate null vectors test the hyperplane distance bound.
    rows = {keep([(j, 1)]) for j, x in enumerate(normal) if x == 0}
    for i, j in combinations(range(len(normal)), 2):
        rows.add(keep([(i, normal[j]), (j, -normal[i])]))
    rows.discard(())
    for row in rows:
        assert sum(normal[j] * x for j, x in row) == 0
        norm = sum(abs(x) for _, x in row)
        for j, x in row:
            if j in retained:
                assert norm - abs(x) >= kappa * norm

    supports = {"free": 0, "retained": 0, "none": 0}
    leakage_checks = ties = 0
    for raw in product(range(-2, 3), repeat=n):
        mass = norm1(raw)
        if sum(raw) or not mass:
            continue
        leaks = [mass - abs(raw[i]) - abs(raw[j]) for i, j in edges] + [mass] * len(edges)
        assert sum(4 * leak < mass for leak in leaks) <= 1
        ties += sum(4 * leak == mass for leak in leaks) >= 2
        for row in rows:
            norm = sum(abs(x) for _, x in row)
            leakage = sum(abs(x) * leaks[j] for j, x in row)
            assert 4 * leakage >= kappa * mass * norm
            leakage_checks += 1

        # raw/2 is a bottom center. At a zero, private digit v/2 must
        # make raw_i*v/4 integral. The sign of v does not affect this test.
        if any(x % 2 for x in raw):
            possible = []
            for j, endpoints in enumerate(edges + [()] * len(edges)):
                if any(all(raw[i] * v % 4 == 0 for i in range(n) if i not in endpoints)
                       for v in (1, 2)):
                    possible.append(j)
            assert len(possible) <= 1
            if possible:
                j = possible[0]
                assert j < len(edges)
                assert {i for i, x in enumerate(raw) if x % 2} == set(edges[j])
                supports["free" if j in free else "retained"] += 1
            else:
                supports["none"] += 1
    assert ties > 0 and all(supports.values())
    print("Projected rank-one leakage", leakage_checks, "cases and K =", 4 / kappa)
    print("Two-edge quarter-mass ties", ties)
    print("Fractional bottom supports", *(f"{key}={value}" for key, value in supports.items()))
    return edges, normal


def reconstruction(edges, normal):
    b = F(1, 16)
    grid = [F(i, 16) for i in range(-16, 17)]
    cases = equality = shifted = 0
    for first, second in product(grid, repeat=2):
        third = b - first - second
        if abs(third) > 1:
            continue
        terms = first, second, third
        distances = [abs(q - round(q)) for q in terms]
        total = sum(distances)
        price = sum(d * (1 - d) for d in distances)
        cross = sum(d * e for i, d in enumerate(distances)
                    for j, e in enumerate(distances) if i != j)
        assert total >= b and price == total * (1 - total) + cross
        assert price >= b * (1 - b)
        if price == b * (1 - b):
            assert sorted(distances) == [0, 0, b]
            equality += 1
            shifted += b - 1 in terms
        cases += 1
    assert shifted and equality > shifted
    print("One-cell decompositions", cases, "minimum", equality, "shifted marks", shifted)

    def edge_pair(first, second):
        return [int(i in (edges.index(first), edges.index(second))) for i in range(len(normal))]

    y = edge_pair((0, 2), (1, 2))
    z = edge_pair((0, 3), (1, 3))
    assert sum(a * t for a, t in zip(y, normal)) == sum(a * t for a, t in zip(z, normal)) == 0
    w = incidence(5, 0, 1)
    v = incidence(5, 2, 3)
    first = [[a * t for t in y] for a in w]
    second = [[a * t for t in z] for a in v]
    fixed = [[a + b for a, b in zip(row, other)] for row, other in zip(first, second)]
    j, h = edges.index((0, 2)), edges.index((0, 3))
    minor = fixed[0][j] * fixed[2][h] - fixed[0][h] * fixed[2][j]
    assert minor == 1
    for r in (1, 8, 128, 4096):
        for i, row in enumerate(fixed):
            for j, entry in enumerate(row):
                a, b = first[i][j], second[i][j]
                assert (r + 1) * a + r * (-a) + (r + 1) * b + r * (-b) == entry
    print("Integer corrections", 4 * 4096 + 2, "cancel to a fixed sum with minor", minor)


def verify():
    here = Path(__file__).resolve().parent
    root = here.parents[3]
    folders = [here.parents[1] / "axes" / "threewise-source",
               here.parent / "simplex-price", here.parents[1] / "axes" / "padding-family", here]
    entries = 0
    for folder in folders:
        for manifest, base in ((folder / "inputs.sha256", root), (folder / "SHA256SUMS", folder)):
            for line in manifest.read_text().splitlines():
                digest, name = line.split("  ", 1)
                assert sha256((base / name).read_bytes()).hexdigest() == digest, name
                entries += 1
        out = subprocess.check_output([sys.executable, "-B", str(folder / "check.py")], cwd=root)
        assert out == (folder / "check.txt").read_bytes(), folder.name
    print("Verified", entries, "manifest entries and", len(folders), "transcripts")


if __name__ == "__main__":
    assert __debug__
    if sys.argv[1:] == ["--verify"]:
        verify()
    else:
        assert not sys.argv[1:]
        geometry()
        moment_controls()
        reconstruction(*private_support())
