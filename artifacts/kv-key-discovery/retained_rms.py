#!/usr/bin/env python3
"""Certify RMS-scaled error of the deterministic retained attention output."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import (
    _slack, down, exp_bounds, norm_bounds, positive_sum_bounds, scores,
    scores_shifted_exact, sqrt_upper, up,
)
from replay_li_levels import decode


TOL = down(.05)
TINY = np.nextafter(0., 1.)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def root_lower(square):
    candidate = np.maximum(0., down(down(np.sqrt(square))))
    return np.where(up(candidate * candidate) <= square, candidate, 0.)


def positive_dot(a, b):
    """Nonnegative dot bounds with relative summation and subnormal slack."""
    nominal = np.einsum("hi,ij->hj", a, b, optimize=False)
    slack = _slack(a.shape[1] + 2)
    absolute = (16 * a.shape[1] + 32) * TINY
    return (np.maximum(0., down(down(nominal * (1. - slack)) - absolute)),
            up(up(nominal * (1. + slack)) + absolute))


def retained_value(q, key, val, norm_lo, vmax, eta):
    if vmax == 0.:
        return np.zeros((len(q), val.shape[1])), np.zeros(len(q))
    slo, shi = scores(q, key)
    shift = shi.max(1, keepdims=True)
    out, pressure = enclose_output(val, norm_lo, vmax, eta, down(slo - shift), up(shi - shift))
    # A huge common score can make ordinary absolute bounds too wide even
    # after retaining every key. The paid exact keys support integer
    # differences from a true maximum without the common-offset loss.
    if np.any(~np.isfinite(pressure) | ((eta == 0.) & (pressure > TOL))):
        shifted_lo, shifted_hi = scores_shifted_exact(q, key)
        out, pressure = enclose_output(val, norm_lo, vmax, eta, shifted_lo, shifted_hi)
    return out, pressure


def enclose_output(val, norm_lo, vmax, eta, score_lo, score_hi):
    wlo, whi = exp_bounds(score_lo, score_hi)
    dlo, dhi = positive_sum_bounds(wlo)[0], positive_sum_bounds(whi)[1]
    if np.any(dlo <= 0.):
        return np.zeros((len(wlo), val.shape[1])), np.full(len(wlo), np.inf)
    pos, neg = np.maximum(0., val), np.maximum(0., -val)
    nlo = down(positive_dot(wlo, pos)[0] - positive_dot(whi, neg)[1])
    nhi = up(positive_dot(whi, pos)[1] - positive_dot(wlo, neg)[0])
    clo = down(nlo / np.where(nlo >= 0, dhi[:, None], dlo[:, None]))
    chi = up(nhi / np.where(nhi >= 0, dlo[:, None], dhi[:, None]))
    # This particular representable output is covered by the radius of the
    # enclosing coordinate intervals. Raw dot truth does not enter this test.
    out = 0.5 * clo + 0.5 * chi
    rounding = norm_bounds(up(np.maximum(np.abs(out - clo), np.abs(chi - out))))[1]
    center_max = norm_bounds(np.maximum(np.abs(clo), np.abs(chi)))[1]
    val2lo = np.maximum(0., down(norm_lo * norm_lo))
    qlo = positive_sum_bounds(np.maximum(0., down(wlo * val2lo)))[0]
    retained_mean_square = np.maximum(0., down(qlo / dhi))
    lower_rms = root_lower(np.maximum(0., down(down(1. - eta) * retained_mean_square)))
    numerator = up(rounding + up(eta * up(vmax + center_max)))
    safe = up(np.divide(numerator, lower_rms, out=np.full_like(numerator, np.inf),
                        where=lower_rms > 0))
    no_scale = lower_rms == 0.
    if np.any(no_scale):
        # If the nonzero values have extremely small total mass, weighted
        # Cauchy--Schwarz bounds zero's error without dividing by a tiny RMS.
        has_signal = np.any(val != 0., axis=1)
        signal = positive_sum_bounds(whi[:, has_signal])[1]
        signal_cap = np.minimum(1., up(up(signal / dlo) + eta))
        out[no_scale] = 0.
        subnormal = (signal_cap > 0.) & (signal_cap < np.finfo(float).tiny)
        scaled = np.where(subnormal, np.ldexp(signal_cap, 1022), signal_cap)
        upper = sqrt_upper(scaled)
        safe[no_scale] = np.where(subnormal, up(np.ldexp(upper, -511)), upper)[no_scale]
    return out, safe


def miss_cap(u, d):
    u, d = np.asarray(u), np.asarray(d)
    return np.where(u == 0, 0., up(u / down(d + u)))


def mask_from_receipt(arm, pool, n):
    bitfield = np.frombuffer(bytes.fromhex(arm["opened_hex"]), dtype=np.uint8)
    opened = np.unpackbits(bitfield, bitorder="little")[:pool // 2].astype(bool)
    return np.r_[np.repeat(opened, 2), np.ones(n - pool, dtype=bool)]


def summarize(rows):
    summary = {}
    for workload in ("pg19", "ruler"):
        cohort = [r for r in rows if r["workload"] == workload]
        measurements = {}
        for name in ("pure", "joint"):
            reads = [r["arms"][name] for r in cohort]
            p95 = sorted(max(r["pressure"]) for r in reads)[(95 * len(reads) - 1) // 100]
            key_fractions = sorted(x["priced_key_bytes"] / (256 * r["n"]) for x, r in zip(reads, cohort))
            total_fractions = sorted(x["priced_key_value_bytes"] / (512 * r["n"]) for x, r in zip(reads, cohort))
            measurements[name] = {
                "groups": len(reads), "passes": sum(r["passes"] for r in reads),
                "p95_pressure": p95,
                "p95_key_fraction_dense": key_fractions[(95 * len(reads) - 1) // 100],
                "p95_total_fraction_dense": total_fractions[(95 * len(reads) - 1) // 100],
                "max_observed_error": max(max(r["observed_error"]) for r in reads),
                "max_exact_fallback_pressure": max(max(r["dense_fallback_pressure"])
                                                   for r in reads if not r["passes"])
                    if any(not r["passes"] for r in reads) else 0.,
            }
        summary[workload] = measurements
    return summary


def replay(capture, manifest, paired):
    ids = {(r["prompt"], r["layer"], r["group"], r["position"]): r for r in paired["rows"]}
    assert len(ids) == 256
    rows = []
    for p in manifest["prompts"]:
        for filename in p["layer_file_sha256"]:
            layer = int(Path(filename).stem.split("_")[-1])
            source = capture / p["id"] / filename
            assert sha(source) == p["layer_file_sha256"][filename]
            with np.load(source, allow_pickle=False) as operands:
                assert operands["query_positions"].tolist() == p["query_positions"]
                qq, kk, vv = (operands[name] for name in ("q", "k", "v"))
            for group in range(2):
                keys, values = decode(kk[:, group]), decode(vv[:, group])
                norms_lo, norms_hi = norm_bounds(values)
                v2 = np.einsum("ij,ij->i", values, values)
                for offset in manifest["primary_offsets"]:
                    pos = p["query_positions"][offset]
                    n = pos + 1
                    arm = ids[p["id"], layer, group, pos]
                    assert arm["n"] == n
                    pool = arm["pool"]
                    q = decode(qq[offset, group * 6:(group + 1) * 6])
                    vals = values[:n]
                    vmax = norms_hi[:n].max()
                    true_score = q @ keys[:n].T / np.sqrt(q.shape[1])
                    w = np.exp(true_score - true_score.max(1, keepdims=True))
                    truth = (w @ vals) / w.sum(1)[:, None]
                    rms = np.sqrt((w @ v2[:n]) / w.sum(1))
                    output = {}
                    for name in ("pure", "joint"):
                        cut = arm["arms"]["40"][name]
                        keep = mask_from_receipt(cut, pool, n)
                        assert keep.shape == (n,)
                        eta = miss_cap(cut["U"], cut["D"])
                        assert np.all(eta <= .025 + 1.e-13)
                        approx, pressure = retained_value(q, keys[:n][keep], vals[keep],
                                                          norms_lo[:n][keep], vmax, eta)
                        obs = np.linalg.norm(approx - truth, axis=1) / rms
                        assert np.all(obs <= pressure + 1.e-12)
                        passed = bool(np.all(pressure <= TOL))
                        dense_pressure = []
                        if not passed:
                            _, rebuilt = retained_value(q, keys[:n], vals, norms_lo[:n], vmax, np.zeros(len(q)))
                            assert np.all(rebuilt <= TOL)
                            dense_pressure = rebuilt.tolist()
                        key_read = cut["paid_key_bytes"] if passed else arm["packed_bytes"]
                        rows_v = int(keep.sum()) if passed else n
                        if passed and name == "joint":
                            # This arm serves both outputs. Charge even a light
                            # sample whose exact key stays unopened.
                            rows_v += cut["sampled_value_rows_outside_retained"]
                        output[name] = {"retained": int(keep.sum()), "passes": passed, "eta": eta.tolist(),
                                        "priced_key_bytes": key_read,
                                        "priced_key_value_bytes": key_read + 256 * rows_v + 128,
                                        "pressure": pressure.tolist(), "observed_error": obs.tolist(),
                                        "dense_fallback_pressure": dense_pressure}
                    rows.append({key: arm[key] for key in ("prompt", "layer", "group", "position", "workload", "n")}
                                | {"arms": output})
        print(p["id"], flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "paired", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_bytes())
    with gzip.open(args.paired, "rt") as stream:
        paired = json.load(stream)
    rows = replay(args.captures, manifest, paired)
    summary = summarize(rows)
    print(json.dumps(summary, indent=2))
    digest = {"source": sha(Path(__file__)), "manifest": sha(args.manifest), "paired": sha(args.paired)}
    args.output.write_text(json.dumps({"sha256": digest, "summary": summary, "rows": rows},
                                     separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
