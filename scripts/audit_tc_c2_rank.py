#!/usr/bin/env python3
"""Exact obstruction to a rescaled constant diagonal plus 16 directions."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from audit_tc_c2_directional import dot, lattice, sha256

RATIOS = (F(2, 19), F(1), F(2), F(10), F(25), F(50), F(100))


def positive(matrix):
    """Strict Sylvester criterion via fraction-free elimination, no pivoting."""
    a = [row.copy() for row in matrix]
    previous = 1
    for j in range(len(a)):
        pivot = a[j][j]
        if pivot <= 0:
            return False
        for i in range(j+1, len(a)):
            for k in range(j+1, len(a)):
                u, v = divmod(pivot*a[i][k]-a[i][j]*a[j][k], previous)
                if v:
                    raise ArithmeticError("inexact Bareiss division")
                a[i][k] = u
        previous = pivot
    return True


def audit(x):
    a, scale = lattice(x)
    n, d = x.shape
    if not 17 <= n < d:
        raise ValueError("need at least 17 rows and a nontrivial column nullspace")
    ids = [j*(n-1)//16 for j in range(17)]
    energies = [dot(row, row) for row in a]
    energy = sum(energies)
    if energy <= 0:
        raise ValueError("positive energy required")
    gram = [[dot(a[i], a[j]) for j in ids] for i in ids]
    tested = {}
    for r in RATIOS:
        matrix = [[50*d*r.denominator*z-(i == j)*r.numerator*energy
                   for j, z in enumerate(row)] for i, row in enumerate(gram)]
        tested[str(r)] = positive(matrix)
    if list(tested.values()) != sorted(tested.values(), reverse=True):
        raise AssertionError("non-monotone test")
    bound = max((r for r in RATIOS if tested[str(r)]), default=F(0))
    return dict(exact_damping=str(F(energy, 50*d*scale**2)), rows=ids,
                first_row_fraction=str(F(energies[0], energy)),
                largest_row_fraction=str(F(max(energies), energy)),
                strict_tests=tested, certified_ratio=str(bound) if bound else None,
                strict_eta_lower_bound=str(bound/(bound+2)) if bound else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", nargs="+", type=Path)
    parser.add_argument("--trace", nargs="+", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    if args.self_test:
        # Equal eigenvalues, singular last pivot, positive leading diagonal
        # but indefinite Schur complement, and a zero first pivot.
        assert positive([[5, -1, 0], [-1, 4, 1], [0, 1, 3]])
        assert not positive([[3, 6], [6, 12]])
        assert not positive([[1, 2], [2, 1]])
        assert not positive([[0, 2], [2, 3]])
        a = np.eye(17, 34, dtype=np.float32)
        tests = audit(a)["strict_tests"]
        assert not tests["100"] and tests["50"]  # 1 = 100 lambda
        a[1] = a[0]
        assert not any(audit(a)["strict_tests"].values())
        print(json.dumps(dict(controls=6)))
        return
    if not args.trace or not args.audit:
        parser.error("supply the pinned audits and input paths")
    pins = {r["source"]["sha256"]: r for p in args.audit for r in map(json.loads, p.read_text().splitlines())}
    for path in args.trace:
        pin = pins[sha256(path)]
        if not pin["source"]["pin_verified"] or pin["source"]["file"] != path.name:
            raise ValueError("unverified input")
        with np.load(path, allow_pickle=False) as f:
            x = f["activations"]
        start = perf_counter()
        result = audit(x)
        duration = perf_counter()-start
        if result["exact_damping"] != pin["exact_damping"]:
            raise AssertionError("damping mismatch")
        print(json.dumps(dict(**result, source=pin["source"], seconds=duration,
                              script_sha256=sha256(Path(__file__)))), flush=True)


if __name__ == "__main__":
    main()
