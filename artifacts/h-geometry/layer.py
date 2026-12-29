"""A synthetic W4A4 witness using the project's Walsh transform and quantizer."""

from fractions import Fraction as F
from itertools import product
from math import prod, sqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from replay_hadamard_practical import quantized_groups
from replay_hadamard_signs import walsh


def check_grid():
    scale = F(9, 70)
    exact = 2 * (128**2 - 47**2)
    assert exact == 56 * (175*scale)**2 == 28350
    assert 80 * (128*scale)**2 == F(5308416, 245)
    # Bounds for both perturbed operands in units of 2/sqrt(d).
    for peak, magnitudes, codes, multiplier in [
        (175, [175, 81, 0], [7, 4, 0], 56),
        (128, [128, 47], [7, 3], 80),
    ]:
        for a, code in zip(magnitudes, codes):
            for direction in (-1, 1):
                c = (a + direction*F(1, 16)) / ((peak - direction*F(1, 16))*scale)
                assert min(7, max(-7, round(c))) == code
        for sign in (-1, 1):
            prediction = multiplier*((peak + sign*F(1, 16))*scale)**2
            for target in (exact-33, exact+33):
                loss = ((prediction-target)/target)**2
                assert (loss < F(1, 250000) if peak == 175 else loss > F(54, 1000))


def check(width):
    x = np.zeros((2, width), dtype=np.float64)
    x[:, :4] = [[128, 128, 47, 47], [128, 128, -47, -47]]
    reference = x[0] @ x[1]
    masks = list(product((-1, 1), repeat=4))
    responses, results = [], {}
    for active in masks:
        s = np.ones(width)
        s[:4] = active
        raw = walsh(x*s)
        responses.append(raw)
        odd = prod(active) == -1
        assert np.max(np.abs(raw), axis=1).tolist() == [256 if odd else 350]*2
        # Same signed INT4 reconstruction policy as the W4A4 group benchmark.
        z = (raw/sqrt(width)).astype(np.float32)
        q, _ = quantized_groups(z, np.abs(z).max(axis=1, keepdims=True), 0.90)
        dot = q[0] @ q[1]
        nmse = ((dot-reference)/reference)**2
        assert nmse > 0.054 if odd else nmse < 1e-12
        results.setdefault(odd, []).append((dot, nmse))
    assert all(len(items) == 8 for items in results.values())
    pairs = 0
    budget = 2*np.sum(x*x, axis=1)[:, None]
    for i, j in product(range(16), repeat=2):
        energy = responses[i]**2 + responses[j]**2
        if np.all(energy <= budget):
            assert np.all(energy == budget)
            assert prod(masks[i]) == prod(masks[j]) == -1
            pairs += 1
    assert pairs == 32
    print("width", width, "reference", int(reference), "optimal ordered pairs", pairs)
    for odd in (False, True):
        print("odd" if odd else "even", "prediction / NMSE",
              min(results[odd]), max(results[odd]))


if __name__ == "__main__":
    check_grid()
    for width in (4, 512):
        check(width)
