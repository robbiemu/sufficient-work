"""Independent integer factor-product and floating-point likelihood-ratio replays."""
import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np


SCREEN = Path(__file__).resolve().parents[2] / "native-screen"
RANKS = (1, 2, 4, 8, 16, 32, 64, 96, 127)
LAYERS = (0, 13, 27)


def physical(words):
    return (words.astype("<u4") << 16).view("<f4").astype(np.float64)


def integer_grid(values):
    # The largest reduced denominator works for these inputs, which have at
    # least one entry with a nontrivial power-of-two denominator.
    vals = np.unique(values)
    ratios = [float(v).as_integer_ratio() for v in vals]
    d = max(b for _, b in ratios)
    shift = d.bit_length() - 1
    assert d == 1 << shift
    a = np.ldexp(values, shift)
    assert abs(a).max() < 2**52 and np.all(a == np.trunc(a))
    return a.astype(np.int64), shift


def factors(basis):
    ratios = [float(v).as_integer_ratio() for v in basis.flat]
    denom = max(d for _, d in ratios)
    return (np.array([n * (denom // d) for n, d in ratios], dtype=object).reshape(basis.shape),
            denom)


def dot_wide(keys, direction):
    # Split a wide *query* into exact signed radix digits and multiply each
    # digit on the native integer matrix. Recombine only one integer per row.
    kmax = max(abs(int(keys.min())), abs(int(keys.max())))
    bits = 61 - (128 * max(1, kmax)).bit_length()
    assert bits > 0
    mask = (1 << bits) - 1
    sign = np.sign(direction)
    magnitude = abs(direction)
    result = np.zeros(len(keys), dtype=object)
    offset = 0
    while np.any(magnitude):
        digit = ((magnitude & mask) * sign).astype(np.int64)
        result += (keys @ digit).astype(object) << offset
        magnitude >>= bits
        offset += bits
    return result


def box_widths(keys, pnum, den, allowance):
    # Round half upward with divmod, independently checking the signed error.
    scaled = pnum * (1 << 20)
    whole = scaled // den
    rem = scaled % den
    rounded = whole + (2 * rem >= den).astype(int)
    assert np.all(2 * abs((pnum << 20) - den * rounded) <= den)
    rounded = rounded.astype(np.int64)
    max_key = max(abs(int(keys.min())), abs(int(keys.max())))
    limit = max_key * (int(np.abs(rounded).sum(axis=0).max()) + (1 << 20))
    assert limit < 2**62
    # Each BLAS product below is exactly integral, including every partial
    # sum. Splitting the rounded matrix keeps the two bounds below 2**53.
    high, low = np.divmod(rounded, 1 << 12)
    assert max_key * max(int(np.abs(x).sum(axis=0).max()) for x in (high, low)) < 2**53
    kfloat = keys.astype(np.float64)
    hi = (kfloat @ high.astype(np.float64)).astype(np.int64)
    lo = (kfloat @ low.astype(np.float64)).astype(np.int64)
    correction = (keys << 20) - ((hi << 12) + lo)
    return correction.max(axis=0) - correction.min(axis=0) + 2 * allowance


def compare_width(ticks, den, published):
    ticks, den = int(ticks), int(den)
    passed = (50 * ticks) ** 2 <= 128 * den ** 2
    assert passed == published["half_range_0p01_gate"]
    with localcontext() as ctx:
        ctx.prec = 65
        value = (Decimal(ticks) / Decimal(den)) / Decimal(128).sqrt()
        assert abs(value - Decimal(published["score_oscillation_approx"])) <= max(value, 1) * Decimal("4e-35")
    return passed, float(value)


def softmax(x):
    e = np.exp(x - x.max())
    return e / e.sum()


def chi_check(keys, vals, q, coordinates, basis_q, rank, expected):
    p = softmax(keys @ q / math.sqrt(128))
    pp = softmax(coordinates[:, :rank] @ basis_q[:rank] / math.sqrt(128))
    assert np.all(p > 0) and np.all(pp > 0)
    chi2 = ((pp - p) ** 2 / p).sum()
    sqnorm = np.einsum("ij,ij->i", vals, vals)
    m2, mp2 = p @ sqnorm, pp @ sqnorm
    ratio = math.sqrt(mp2 / m2)
    error = np.linalg.norm((pp - p) @ vals) / math.sqrt(m2)
    results = {"chi2": chi2, "chi_bound": math.sqrt(chi2), "ratio": ratio,
               "proxy_exact_error": error, "bound_c039": math.sqrt(chi2) + .039 * ratio,
               "bound_c0028": math.sqrt(chi2) + .0028 * ratio}
    for field, value in results.items():
        assert math.isclose(value, expected[field], rel_tol=2e-9, abs_tol=1.5e-10), (field, value, expected)
    assert error <= math.sqrt(chi2) + 2e-12
    return results


def audit(layer):
    with np.load(SCREEN / f"capture/layer-{layer:02}.npz", allow_pickle=False) as z:
        key_values = physical(z["key_words"])
        val_values = physical(z["value_words"])
        query_values = physical(z["query_words"])
        positions = list(map(int, z["query_positions"]))
    author = json.loads((SCREEN / f"receipts/projection-{layer:02}.json").read_text())
    exploratory = json.loads((SCREEN / "receipts/exploratory-chi2.json").read_text())
    lookup = {(row["n"], row["h"], row["r"]): row for row in exploratory if row["layer"] == layer}
    assert len(lookup) == 4 * 2 * 9
    totals = {r: defaultdict(int) for r in RANKS}
    witnesses = []
    near = defaultdict(list)
    hw = sha256()
    for j, pos in enumerate(positions):
        n = pos + 1
        panel = author["panels"][j]
        assert panel["rows"] == n and panel["query_position"] == pos
        k, v = key_values[:n], val_values[:n]
        ki, kshift = integer_grid(k)
        assert -kshift == panel["key_integer_lattice_exponent"]
        bpath = SCREEN / f"bases/basis-{layer:02}-{n}.npy"
        b = np.load(bpath, allow_pickle=False)
        assert sha256(bpath.read_bytes()).hexdigest() == panel["basis_file_sha256"]
        centered = k - k.mean(axis=0)
        gram = centered.T @ centered
        diag = b.T @ gram @ b
        lam = np.diag(diag)
        assert np.max(abs(b.T @ b - np.eye(128))) < 4e-14
        assert np.max(abs(diag - np.diag(lam))) < 5e-14 * lam[0]
        assert np.all(lam[:-1] >= lam[1:] - 5e-14 * lam[0])
        bi, d = factors(b)
        scale = d * d
        queries = [integer_grid(q) for q in query_values[j]]
        directions = [scale * q.astype(object) for q, _ in queries]
        products = [bi.T @ q.astype(object) for q, _ in queries]
        pnum = np.zeros((128, 128), dtype=object)
        maxrow = int(abs(ki).sum(axis=1).max())
        allowance = (maxrow + 1) // 2
        coordinates = k @ b
        basis_queries = [b.T @ q for q in query_values[j]]
        for rank in range(1, 128):
            u = bi[:, rank - 1]
            pnum += u[:, None] * u[None, :]
            for h in (0, 1):
                directions[h] -= u * products[h][rank - 1]
            if rank not in RANKS:
                continue
            rec = panel["ranks"][RANKS.index(rank)]
            assert rec["rank"] == rank and rec["rounding_error_ticks_per_coordinate"] == allowance
            assert rec["basis_prefix_sha256"] == sha256(b[:, :rank].tobytes()).hexdigest()
            assert rec["represented_basis_lattice_exponent"] == -(d.bit_length() - 1)
            assert rec["box_lattice_exponent"] == -kshift - 20
            assert abs(lam[rank:].sum() / lam.sum() - rec["unexplained_key_energy_fraction_approx"]) < 1e-13
            widths = box_widths(ki, pnum, scale, allowance)
            field = max(1, (int(widths.max()).bit_length() + 7) // 8)
            assert rec["residual_box_field_bytes"] == field
            for h in (0, 1):
                q, qshift = queries[h]
                exp_scale = 1 << (kshift + qshift)
                scores = dot_wide(ki, directions[h])
                lower, upper = int(scores.argmin()), int(scores.argmax())
                ticks = int(scores[upper] - scores[lower])
                width = sum(abs(int(qi)) * int(di) for qi, di in zip(q, widths, strict=True))
                assert ticks * 2**20 <= width * scale
                published = rec["heads"][h]
                a, av = compare_width(ticks, scale * exp_scale, published["actual_residual"])
                g, gv = compare_width(width, (1 << 20) * exp_scale, published["outward_box"])
                assert published["paid_gate_metadata_B"] == 128 * (1 + field)
                assert published["additional_basis_B_if_used"] == b[:, :rank].nbytes
                totals[rank]["actual_pass"] += int(a)
                totals[rank]["box_pass"] += int(g)
                ch = chi_check(k, v, query_values[j, h], coordinates, basis_queries[h], rank,
                               lookup[n, h, rank])
                for f in ("bound_c039", "bound_c0028", "proxy_exact_error"):
                    pass_chi = ch[f] <= .05
                    assert pass_chi == (lookup[n, h, rank][f] <= .05)
                    totals[rank][f] += int(pass_chi)
                    near[f].append(abs(ch[f] - .05))
                near["metadata_bytes"].append(published["paid_gate_metadata_B"])
                hw.update(f"{n},{h},{rank},{lower},{upper},{ticks},{width},{scale},{exp_scale}\n".encode())
                if rank in (96, 127):
                    witnesses.append({"n": n, "head": h, "rank": rank, "min_row": lower, "max_row": upper,
                                      "residual_oscillation": av, "box_oscillation": gv,
                                      "unexplained_energy_fraction": float(lam[rank:].sum() / lam.sum())})
    return {"layer": layer, "counts_by_rank": totals, "rank_96_127_extrema": witnesses,
            "metadata_B_min_max": [min(near["metadata_bytes"]), max(near["metadata_bytes"])],
            "minimum_distance_to_float_threshold": {f: min(near[f]) for f in
                ("bound_c039", "bound_c0028", "proxy_exact_error")},
            "exact_extrema_digest": hw.hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps([audit(i) for i in LAYERS], indent=2) + "\n")
