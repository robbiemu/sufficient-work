"""Independent exact controls for the dependence article. Run from the repository root."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import isqrt, prod
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
TREE = HERE.parents[1]
ROOT = TREE.parents[1]
SOURCES = (
    "axes/two-wise", "axes/dependence-gap", "axes/padding-gap",
    "axes/padded-triples", "axes/threewise-source", "axes/padding-family",
    "axes/pair-width", "axes/weak-pair", "axes/mode-width",
    "reviews/pair-width", "reviews/weak-pair",
)


def verify_manifest(manifest, base):
    for line in manifest.read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        actual = sha256((base / name).read_bytes()).hexdigest()
        assert actual == expected, (manifest, name)


def references():
    verify_manifest(HERE / "inputs.sha256", ROOT)
    for name in SOURCES:
        directory = TREE / name
        verify_manifest(directory / "inputs.sha256", ROOT)
        verify_manifest(directory / "SHA256SUMS", directory)
        run = subprocess.run(
            [sys.executable, "-B", str(directory / "check.py")],
            cwd=ROOT, capture_output=True, check=True,
        )
        assert run.stdout == (directory / "check.txt").read_bytes(), name
    print(f"{len(SOURCES)} upstream transcripts matched and their two manifests verified.")


def hit_moment(law, subset):
    return sum(mass * prod(bits[i] for i in subset) for bits, mass in law.items())


def four_letters():
    words = tuple(product(range(2), repeat=4))
    law = {w: F({0: 3, 1: 3, 4: 1}.get(sum(w), 0), 16) for w in words}
    p = F(1, 4)
    for size in range(3):
        for subset in combinations(range(4), size):
            assert hit_moment(law, subset) == p**size
    assert hit_moment(law, (0, 1, 2)) == p**2
    assert all(a*b == c*d for (a, b, c, d), mass in law.items() if mass)

    def error(dist):
        return sum(mass*(a*b-c*d)**2 for (a, b, c, d), mass in dist.items())

    losses = []
    for parity in (0, 1):
        dist = {w: F(1, 8) for w in words if sum(w) % 2 == parity}
        for size in range(4):
            for subset in combinations(range(4), size):
                assert hit_moment(dist, subset) == F(1, 2)**size
        losses.append(error(dist))
    independent = error({w: F(1, 16) for w in words})
    assert [*losses, independent] == [F(1, 4), F(1, 2), F(3, 8)]
    print("Four-letter cancellation has six independent pairs and a triple hit of 1/16.")
    print("Two three-wise laws give variances 1/4 and 1/2 at identical fair centers. Full gives 3/8.")


def five_vertex_controls():
    b = F(1, 128)
    first = 10*F(1, 4) + 20*b*(1-b)
    second = sum(F(j, 16)*(1-F(j, 16)) for j in range(1, 11))
    rank = 10 + 5 - 1
    assert (first, second, 2*rank*35) == (F(10875, 4096), F(495, 256), 980)
    # Lower rational square roots give upper bounds on the four costs.
    scale = 10**8
    length = sum(F(j*(9-j)*scale, isqrt(j*(j+1)*scale**2)) for j in range(1, 5))
    assert F(1, 8192) < b*(length-20) < F(813, 100000)
    print("Five-vertex endpoint 10875/4096, 495/256, 980 bits. Independent upper bound below 0.008130.")


def pair_width_controls():
    cases = 0
    for dim, rank in ((3, 1), (4, 2), (35, 14), (150, 54)):
        alpha = F(1, 4*dim*rank**2)
        cutoff = 8*dim/alpha
        event_bound = 4*dim**4
        scale = int(4*event_bound*(1+cutoff))
        previous = None
        for t in range(32):
            sigma = F(1, 16**t)
            target = 4*event_bound*dim*(1+cutoff)**2*scale**2/(sigma*alpha)
            root = isqrt(target.numerator // target.denominator)
            slots = max(scale**2, root+int(root**2 < target))
            assert slots >= scale**2 and slots**2 >= target
            assert slots == scale**2 or (slots-1)**2 < target
            costs = [
                (1+cutoff)*scale/slots,
                dim*(1+cutoff)**2*scale**2/(slots**2*alpha*sigma),
                (1+cutoff)/scale,
                (1+cutoff)**2/slots,
            ]
            assert max(costs) <= F(1, 4*event_bound)
            if previous is not None:
                assert previous <= slots <= 4*previous
            previous = slots
            cases += 1
    availability = (F(1, 5), F(1, 8))
    requested = F(1, 60)
    corrected = requested / prod(availability)
    restored = 0
    for bits in product((0, 1), repeat=2):
        probability = prod(p if bit else 1-p for p, bit in zip(availability, bits))
        restored += probability*corrected*prod(bits)
    assert corrected == F(2, 3) and restored == requested
    assert requested*prod(availability) == F(1, 2400)
    print(f"{cases} pairwise width tests satisfy all four probability caps. Availability compensation restores 1/60.")


def weak_block():
    edges = list(combinations(range(10), 2))
    cells = list(combinations(range(10), 5))
    counts = Counter(edge for cell in cells for edge in combinations(cell, 2))
    assert len(cells) == 252 and set(counts) == set(edges)
    assert set(counts.values()) == {56}
    assert 252*20 == 56*90 and 252*20 != 35*90
    # Nonuniform test costs exercise the weighted identity as well as the count.
    costs = {edge: F((i*i+1) % 29, 17) for i, edge in enumerate(edges)}
    across = sum(costs[edge] for cell in cells for edge in combinations(cell, 2))
    assert across == 56*sum(costs.values())
    cut = F(1, 4096)
    slope = F(1, 32768)
    assert 56*cut < F(1, 64) and 2*12*56*cut < 1
    assert 45*(12*56*slope)**2 < 10 and 6*slope <= cut
    h = F(81, 100)**2
    assert (9-h)**2 < (9+h)**2*F(3, 4)
    assert F(181, 19) < 10 and 2*F(4, 3)**2 < 4
    assert 20*F(14, 3)**2 > (20+F(1, 64))**2
    # Extreme absolute distributions of a centered vector put half on a pair.
    weak_edges = tuple(combinations(range(5), 2))
    forbidden_counts = [
        sum(vertex not in edge for edge in row_pair for vertex in col_pair)
        for row_pair in combinations(weak_edges, 2)
        for col_pair in combinations(range(5), 2)
    ]
    assert len(forbidden_counts) == 450 and min(forbidden_counts) == 1
    b, delta = F(1, 1024), F(1, 2**80)
    assert b*slope > 16*delta and F(1, 2) > 35*b+1120*delta
    sides = [(i, (i+j) % 5) for i in range(5) for j in (1, 2)]
    incidence = [[int(i == v)-int(j == v) for v in range(5)] for i, j in sides]
    sums = [sum(abs(incidence[i][v]-incidence[j][v]) for i, j in edges) for v in range(5)]
    assert max(sums) == 32
    bound = F(120)/b
    assert 33*max(sums)/(10*b) <= bound
    required = 2 / (9*bound**2*delta)
    assert required == F(36028797018963968, 2025)
    k = 4_218_057
    assert (k-1)*(k-2) < required <= k*(k-1)
    assert 300*k == 1_265_417_100
    print("All 45 edges occur in 56 of 252 five-sets. Weighted counts and both slope cases pass.")
    print("450 support pairs give minimum leakage 1/4. The inequality first permits 4,218,057 channels and 1,265,417,100 bits.")


def mixed_front():
    # Two unit columns at angle phi with cosine 4/5 and sine 3/5.
    # At B=1/5 the deterministic price is (4 sqrt(14) - 7)/25.
    cap = F(1, 5)
    endpoints = ((0, F(2, 5)), (F(2, 5), 0))
    for index in range(81):
        budget = F(index, 100)
        mass = min(1, budget / F(2, 5))
        loss = [(1-mass)*endpoints[1][i]+mass*endpoints[0][i] for i in range(2)]
        assert loss[1] <= budget and loss[0] == max(F(2, 5)-budget, 0)
    assert 16*14 > (25*cap+7)**2
    # Independent conditional laws can be dependent after the mode is hidden.
    means = (F(1, 4), F(3, 4))
    assert sum(x*x for x in means)/2 == F(5, 16) > (sum(means)/2)**2
    print("81 hard ceilings on a two-orientation segment pass. At 1/5 the deterministic first price is strictly larger.")


if __name__ == "__main__":
    assert __debug__ and sys.version_info[:2] == (3, 11)
    references()
    four_letters()
    five_vertex_controls()
    pair_width_controls()
    weak_block()
    mixed_front()
