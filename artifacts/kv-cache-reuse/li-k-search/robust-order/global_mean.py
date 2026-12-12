"""Paid global-mean comparison, followed by a verifier-only dense uniform error enclosure."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import struct

import numpy as np

from storage import BF_UNIT, DIMENSION, Meter, align, bf_units, _scaled_matrix
from chain import coefficient, dense, emit, fp_units
from chain_replay import independent_matrix, outward_sqrt, ticks_for_exponential, fixture, queries
from panel import heldout, noisy, isotropic
from prefix_compare import price

HEAD = struct.Struct("<HHHH")
GEO_BYTES = HEAD.size + 127 + 128
MEAN_OFFSET = align(GEO_BYTES)
B = 64
TARGETS = (Fraction(39, 1000), Fraction(1, 20))


def compress_widths(widths, lattice_shift):
    maximum = int(max(widths))
    shift = max(0, maximum.bit_length() - 8)
    if maximum > 255 << shift:
        shift += 1
    encoded = np.asarray(-((-widths) // (1 << shift)), dtype=np.uint8)
    return lattice_shift + shift, encoded.tobytes()


def global_packet(rows):
    key, ks = _scaled_matrix(rows["key"], "key")
    values, vs = _scaled_matrix(rows["value"], "value")
    residual = key[:, 1:] - key[:, :1]
    rs, rw = compress_widths(residual.max(axis=0) - residual.min(axis=0), ks)
    os, ow = compress_widths(key.max(axis=0) - key.min(axis=0), ks)
    low = int(rows["key"][np.argmin(key[:, 0]), 0])
    high = int(rows["key"][np.argmax(key[:, 0]), 0])
    header = HEAD.pack(low, high, rs, os)
    payload = header + rw + ow
    sums = values.sum(axis=0, dtype=object)
    mean = emit([int(v) << vs for v in sums], len(rows), BF_UNIT)
    return payload + bytes(MEAN_OFFSET - len(payload)) + mean.tobytes(), mean


def predicate(z, target):
    # z is an exact rational bound for exp(-score_oscillation/2).
    slack = z*z + 2*target*z - 1
    return slack >= 0 and slack*slack >= Fraction(1, 32768)


def test_width(dot_width, target):
    low = Fraction(coefficient(-((dot_width+1)//2), B), 1 << B)
    if predicate(low, target):
        return "pass"
    high = Fraction(min(1 << B, coefficient(-(dot_width//2), B) + 2), 1 << B)
    return "inconclusive" if predicate(high, target) else "too_wide"


def global_query(source, index, n, q, target):
    q = tuple(int(v) for v in q)
    if len(q) != DIMENSION:
        raise ValueError("supply all 128 integer lattice coordinates")
    low, high, rs, os = HEAD.unpack(index.get(0, HEAD.size))
    shear = index.get(HEAD.size, 127)
    width = abs(sum(q)) * (bf_units(high) - bf_units(low))
    width += sum(abs(v) * b for v, b in zip(q[1:], shear, strict=True)) << rs
    method = "sheared_width"
    if test_width(width, target) != "pass":
        raw_widths = index.get(HEAD.size+127, 128)
        better = sum(abs(v)*b for v, b in zip(q, raw_widths, strict=True)) << os
        if better < width:
            width, method = better, "ordinary_width"
    if test_width(width, target) == "pass":
        words = np.frombuffer(index.get(MEAN_OFFSET, 4*DIMENSION), dtype="<u4")
    else:
        method = "dense_after_width"
        words = dense(source, n, q)
    return words, method, width


def observer_for(rows, mean):
    keys, ks = independent_matrix(rows["key"])
    values, vs = independent_matrix(rows["value"])
    energy = np.sum(values * values, axis=1)
    vmax = np.max(np.abs(values), axis=0)
    x = [fp_units(w) for w in mean]
    b, guard = 92, 384
    sqrt_floor = isqrt(DIMENSION << (2*guard))

    def observe(q):
        qs = min(((abs(v) & -abs(v)).bit_length()-1 for v in q if v), default=0)
        stripped = [v >> qs for v in q]
        safe = (int(np.abs(keys).max()) * sum(abs(v) for v in stripped)).bit_length() < 62
        scores = keys @ np.asarray(stripped, dtype=np.int64 if safe else object)
        best, worst = int(scores.max()), int(scores.min())
        lookup = {int(s): ticks_for_exponential((best-int(s)) << (ks+qs), b, sqrt_floor, guard)
                  for s in np.unique(scores)}
        lower = np.asarray([lookup[int(s)][0] for s in scores], dtype=object)
        upper = np.asarray([lookup[int(s)][1] for s in scores], dtype=object)
        dl, dh = int(sum(lower)), int(sum(upper))
        unc = dh - dl
        sums = lower @ values
        el, eh = int(lower @ energy) << (2*(vs+16)), int(upper @ energy) << (2*(vs+16))
        assert el > 0  # the three experimental value families have positive energy
        lower_norm = upper_norm = 0
        for j in range(DIMENSION):
            approx = abs(dl*x[j] - (int(sums[j]) << (vs+16)))
            uncertainty = unc * (abs(x[j]) + (int(vmax[j]) << (vs+16)))
            lower_norm += max(0, approx-uncertainty)**2
            upper_norm += (approx+uncertainty)**2
        floor_n = isqrt(lower_norm * 10**24 // (dh*eh))
        lb = f"{floor_n//10**12}.{floor_n%10**12:012d}"
        span = (best-worst) << (qs+ks)
        return dict(actual_uniform_RMS_lower=lb, actual_uniform_RMS_upper=outward_sqrt(upper_norm, dl*el),
                    oracle_width_039=test_width(span, TARGETS[0]), oracle_width_050=test_width(span, TARGETS[1]))
    return observe


def run(family, n):
    rows = {"cycle": fixture, "noise": noisy, "isotropic": isotropic}[family](n)
    raw = rows.tobytes()
    packed, mean = global_packet(rows)
    obs = observer_for(rows, mean)
    held = heldout()
    if family == "cycle" and n == 65536:
        qs = queries()
        held["previous_deliberate"] = [qs[x] for x in ("diffuse", "concentrated", "reverse", "reverse_diffuse")]
    groups = {}
    for name, vectors in held.items():
        observations = [obs(q) for q in vectors]
        out = {}
        for denominator, target in zip(("039", "050"),TARGETS,strict=True):
            s = Meter(lambda addr, size: raw[addr:addr+size])
            i = Meter(lambda addr, size: packed[addr:addr+size])
            single = []
            for q in vectors:
                cs, ci = Meter(s.get), Meter(i.get)
                words, method, width = global_query(cs, ci, n, q, target)
                single.append(dict(branch=method, cold=price(cs, ci),
                                   width_upper_score_approx=round(width / (BF_UNIT**2*DIMENSION**0.5), 10),
                                   output_sha256=sha256(words.tobytes()).hexdigest()))
            out[denominator] = dict(four_head_shared=price(s, i), individual_heads=single)
        groups[name] = dict(queries=observations, targets=out)
    return dict(family=family, rows=n, index_B=len(packed), single_seal_source_read_B=len(raw),
                single_seal_index_write_B=len(packed), source_sha256=sha256(raw).hexdigest(),
                index_sha256=sha256(packed).hexdigest(), rounded_uniform_sha256=sha256(mean.tobytes()).hexdigest(),
                groups=groups)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("family", choices=["cycle", "noise", "isotropic"])
    a.add_argument("n", type=int, choices=[4096, 16384, 65536])
    a.add_argument("--output", type=Path)
    args = a.parse_args()
    text = json.dumps(run(args.family, args.n), indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
