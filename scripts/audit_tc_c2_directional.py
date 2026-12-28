#!/usr/bin/env python3
"""Independently certify C2 codes on binary32 traces via integer residuals.

NumPy proposes sample-space solves. Only Python integers decide whether the
resulting intervals force the codes. This is an offline full-input audit.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from math import isqrt
from operator import mul
from pathlib import Path
import platform
from time import perf_counter

import numpy as np


def lattice(matrix):
    """Return A, S with matrix = A/S, interpreting binary32 bits exactly."""
    if matrix.ndim != 2 or matrix.dtype != np.float32 or not matrix.size:
        raise ValueError("nonempty native binary32 matrix required")

    def units(bits):
        exponent = (bits >> 23) & 255
        if exponent == 255:
            raise ValueError("nonfinite binary32 input")
        significand = bits & ((1 << 23) - 1)
        if exponent:
            significand += 1 << 23
        return (-significand if bits >> 31 else significand) << max(exponent - 1, 0)

    rows = [[units(b) for b in row] for row in matrix.view(np.uint32).tolist()]
    # Initially the unit is 2^-149. Divide out common powers of two.
    factor = min((v & -v for row in rows for v in row if v), default=1)
    factor = min(factor, 1 << 149)
    return [[v // factor for v in row] for row in rows], (1 << 149) // factor


def propose(x, damping):
    """Untrusted FP64 rank-one inverse sweep, no factor from the replay."""
    inverse = np.eye(len(x)) / float(damping)
    y = np.empty_like(x, dtype=np.float64)
    for j in reversed(range(x.shape[1])):
        col = x[:, j].astype(np.float64)
        u = np.einsum("ij,j->i", inverse, col)
        denom = 1 + np.sum(u * col)
        y[:, j] = u / denom
        inverse -= np.outer(u, u) / denom
    return y


def dot(a, b):
    return sum(map(mul, a, b))


def keys(columns, scale, energy, trial):
    """For every suffix form B = E I + 50d A_T A_T' and ||B h - 50d D a_j||²."""
    d, n = len(columns), len(columns[0])
    if trial.shape != (n, d) or not np.isfinite(trial).all():
        raise ValueError("invalid trial")
    gram = [[energy if i == j else 0 for j in range(n)] for i in range(n)]
    out = [None] * d
    for j in reversed(range(d)):
        ratios = [float(v).as_integer_ratio() for v in trial[:, j]]
        common = max(b for _, b in ratios)  # dyadic denominators
        h = [a * (common // b) for a, b in ratios]
        denom = common * scale  # h / D is the trial key for A = scale * X
        col = columns[j]
        residual_sq = 0
        for i, v in enumerate(col):
            t = (50 * d) * v
            row = gram[i] = [a + t*b for a, b in zip(gram[i], col, strict=True)]
            residual_sq += (dot(row, h) - t * denom) ** 2
        out[j] = h, denom, residual_sq
    return out


def decide(center, denom, product, energy):
    """Center c/N, squared radius P/(E N)². Never compare floating endpoints."""
    q = max(-3, min(3, round(Fraction(center, denom))))
    # gap / (2N) is the distance to the nearest finite cell boundary.
    left = 2 * center - (2*q - 1) * denom
    right = (2*q + 1) * denom - 2 * center
    gap = right if q == -3 else left if q == 3 else min(left, right)
    strict = gap > 0 and (energy * gap)**2 > 4 * product
    # A zero-radius interval is a singleton, including at an even tie.
    return q, gap, strict or (gap == 0 and product == 0)


def audit(x, raw, trial=None, visits=None):
    columns, scale = lattice(x.T)
    weights, _ = lattice(raw)
    d, n = len(columns), len(columns[0])
    energy = sum(dot(col, col) for col in columns)
    if not energy or raw.shape[1] != d:
        raise ValueError("positive energy and matching widths required")
    damping = Fraction(energy, 50*d*scale**2)
    if trial is None:
        trial = propose(x, damping)
    plan = keys(columns, scale, energy, trial)

    # Record outward bounds in units of 10^-18. Only decide() controls acceptance.
    unit = 10**18
    min_margin = min_slack = None
    max_radius = ties = 0
    failures, bank = [], []
    for i, row in enumerate(weights):
        width = max(map(abs, row)) or 1
        prefix = [0] * n
        codes = []
        for j, (h, denom, residual_sq) in enumerate(plan):
            c = 3 * row[j] * denom - dot(h, prefix)
            base = denom * width
            product = residual_sq * dot(prefix, prefix)
            q, gap, safe = decide(c, base, product, energy)
            if visits is not None:
                visits.append((i, j, Fraction(c, base), Fraction(product, (energy * base)**2)))
            margin = gap * unit // (2 * base)
            radius = isqrt((product * unit**2 - 1) // (energy * base)**2) + 1 if product else 0
            if not safe:
                failures.append(dict(row=i, column=j, margin_floor=margin, radius_ceil=radius))
                break
            if not gap:
                ties += 1
            else:
                min_margin = margin if min_margin is None else min(margin, min_margin)
                slack = margin - radius
                min_slack = slack if min_slack is None else min(slack, min_slack)
            max_radius = max(max_radius, radius)
            codes.append(q)
            f = q * width - 3 * row[j]
            prefix = [a + f*b for a, b in zip(prefix, columns[j], strict=True)]
        bank.append(codes)
    digest = None if failures else hashlib.sha256(bytes(q % 256 for row in bank for q in row)).hexdigest()
    return dict(n=n, d=d, outputs=len(bank), exact_damping=str(damping), complete=not failures,
                certified_codes=sum(map(len, bank)), prefix_lengths=list(map(len, bank)),
                singleton_ties=ties, bounds_unit="1e-18 grid steps",
                min_positive_margin_floor=min_margin, max_radius_ceil=max_radius,
                min_strict_slack_floor=min_slack, unresolved=failures, codes_sha256=digest)


def sha256(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def trace(path, pins, replays):
    checksum = sha256(path)
    with np.load(path, allow_pickle=False) as data:
        x, raw = data["activations"], data["weight"]
    shapes = dict(activations=list(x.shape), weight=list(raw.shape))
    if pins is not None:
        pin = pins[path.name]
        if pin["sha256"] != checksum or pin["shapes"] != shapes:
            raise ValueError(f"pin mismatch for {path.name}")
    if len(raw) < 16:
        raise ValueError("need at least 16 output rows")
    start = perf_counter()
    result = audit(x, raw[:16])
    elapsed = perf_counter() - start
    matches = []
    for name, digest, receipt in replays:
        if receipt["source"]["sha256"] == checksum:
            same = (result["complete"] and receipt["codes_sha256"] == result["codes_sha256"]
                    and all(receipt[k] == result[k] for k in ("n", "d", "outputs")))
            matches.append(dict(file=name, sha256=digest, codes_sha256=receipt["codes_sha256"], match=same))
    if replays and not matches:
        raise ValueError(f"no replay record for {path.name}")
    return dict(source=dict(file=path.name, sha256=checksum, shapes=shapes, pin_verified=pins is not None),
                script_sha256=sha256(Path(__file__)), python=platform.python_version(), numpy=np.__version__,
                audit_seconds=elapsed, replay_checks=matches, **result)


def self_test():
    from exact_tc_c2_schur import ref_keys, ref_path
    if not __debug__:
        raise RuntimeError("self-test needs assertions")
    rng = np.random.default_rng(518)
    checks = ties = 0
    for i in range(20):
        if i == 0:
            x = np.eye(3, dtype=np.float32)
            raw = np.array([[.5, -1.5, 3], [-2.5, .5, 3], [0, 0, 0]], dtype=np.float32)
            # At the second tie the exact key is orthogonal to the moment,
            # but this approximate key has a nonzero residual norm.
            assert audit(x, raw)["prefix_lengths"] == [1, 1, 3]
            x[1, 1] = 0  # now the second key has an exact zero residual
        else:
            x = rng.normal(size=(1 + i % 5, 3 + i % 4)).astype(np.float32)
            raw = rng.normal(size=(3, x.shape[1])).astype(np.float32)
        visits = []
        result = audit(x, raw, visits=visits)
        assert result["complete"]
        cols = [list(map(Fraction, col)) for col in x.T.tolist()]
        lam = sum(v*v for col in cols for v in col) / (50 * len(cols))
        assert Fraction(result["exact_damping"]) == lam
        ref = ref_keys(cols, lam)
        truth, values = [], []
        for row in raw.tolist():
            step = Fraction(max(map(abs, row))) / 3 or 1
            codes, scalars = ref_path(ref, [Fraction(v)/step for v in row])
            truth.extend(codes)
            values.append(scalars)
        assert hashlib.sha256(np.array(truth, dtype=np.int8).tobytes()).hexdigest() == result["codes_sha256"]
        for r, j, center, r2 in visits:
            assert (center - values[r][j])**2 <= r2
            checks += 1
        ties += result["singleton_ties"]
    # An arbitrary trial must fail closed. Here a zero key would choose 0
    # instead of 1 for the second coordinate.
    x = np.array([[1, 1, 0]], dtype=np.float32)
    raw = np.array([[.25, .375, 3]], dtype=np.float32)
    bad = audit(x, raw, trial=np.zeros_like(x))
    assert bad["prefix_lengths"] == [1] and bad["codes_sha256"] is None
    assert audit(x, raw)["codes_sha256"] == hashlib.sha256(bytes([0, 1, 3])).hexdigest()
    assert ties == 4 and not decide(0, 2, 1, 1)[2]  # radius touches the boundary
    assert decide(-10, 2, 1, 1)[2] and decide(10, 2, 1, 1)[2]  # saturated cells
    bits = np.array([[0, 1, (1 << 31) + 1, 0x7f7fffff]], dtype=np.uint32)
    values, scale = lattice(bits.view(np.float32))
    assert scale == 1 << 149 and values == [[0, 1, -1, ((1 << 24) - 1) << 253]]
    return dict(self_test="passed", rational_enclosures=checks, singleton_ties=ties)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--trace", nargs="+", type=Path, help="NPZ activations and weight matrices")
    inputs.add_argument("--self-test", action="store_true")
    parser.add_argument("--manifest", type=Path, help="capture_tc_traces JSON pins")
    parser.add_argument("--replay", type=Path, nargs="+", help="directional JSONL to match by input SHA-256")
    args = parser.parse_args()
    if args.self_test:
        print(json.dumps(self_test()))
        return
    pins = json.loads(args.manifest.read_text())["files"] if args.manifest else None
    replays = []
    for path in args.replay or []:
        digest = sha256(path)
        replays.extend((path.name, digest, json.loads(line)) for line in path.read_text().splitlines() if line)
    if args.replay and not replays:
        parser.error("empty replay")
    passed = True
    for path in args.trace:
        result = trace(path, pins, replays)
        print(json.dumps(result, allow_nan=False), flush=True)
        passed &= result["complete"] and all(item["match"] for item in result["replay_checks"])
    if not passed:
        raise SystemExit("unresolved cells or replay mismatch")


if __name__ == "__main__":
    main()
