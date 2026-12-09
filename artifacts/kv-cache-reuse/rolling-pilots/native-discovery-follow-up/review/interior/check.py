"""Independent BF16/Decimal check of two native interior-seal controls."""
from argparse import ArgumentParser
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from hashlib import file_digest, sha256
import json
import math
import os
from pathlib import Path
import struct
import sys

import numpy as np


COLD = 65024
WIDTH = 128
CALIBRATIONS = {
    "all": ["pg19-16384", "pg19-32768", "ruler-16384", "ruler-32768", "ruler-65536"],
    "ruler": ["ruler-16384", "ruler-32768", "ruler-65536"],
}
FACTORS = [1.0, 1.25, 1.5, 2.0, 3.0, 4.0]
DOWN = Context(prec=42, rounding=ROUND_FLOOR)
UP = Context(prec=42, rounding=ROUND_CEILING)
MID = Context(prec=42)


def read_json(path):
    return json.loads(path.read_bytes())


def digest(path):
    with path.open("rb") as data:
        return file_digest(data, "sha256").hexdigest()


def decode(words):
    exponent = ((words >> 7) & 255).astype("i2")
    mantissa = (words & 127).astype("i2")
    magnitude = np.ldexp(
        np.where(exponent == 0, mantissa, mantissa + 128).astype(float),
        np.where(exponent == 0, -133, exponent - 134),
    )
    return np.where((words & 0x8000) != 0, -magnitude, magnitude)


def lattice(words):
    exponent = ((words >> 7) & 255).astype("i2")
    mantissa = words & 127
    nonzero = (words & 0x7fff) != 0
    origin = int(exponent[nonzero].min())
    assert origin > 0 and exponent.max() < 255
    unsigned = np.left_shift((mantissa + 128).astype("i8"), np.maximum(0, exponent - origin))
    signed = np.where((words & 0x8000) != 0, -unsigned, unsigned)
    return np.where(nonzero, signed, 0), origin - 134


def exact_dots(query_words, key_words):
    q, qe = lattice(query_words)
    k, ke = lattice(key_words)
    if WIDTH * int(np.abs(q).max()) * int(np.abs(k).max()) >= 2**63:
        raise ArithmeticError("int64 multiplication could overflow")
    return q @ k.T, qe + ke


def weights(dots, scale):
    root = MID.sqrt(Decimal(WIDTH))
    denominator = Decimal(1 << -scale)
    scale_lo = DOWN.divide(Decimal(1), UP.multiply(denominator, MID.next_plus(root)))
    scale_hi = UP.divide(Decimal(1), DOWN.multiply(denominator, MID.next_minus(root)))
    delta = dots - dots.max(axis=1, keepdims=True)
    lo, hi = [], []
    for row in delta:
        row_lo, row_hi = [], []
        for difference in map(int, row):
            x = Decimal(difference)
            row_lo.append(MID.next_minus(MID.exp(DOWN.multiply(x, scale_hi))) if x else Decimal(1))
            row_hi.append(MID.next_plus(MID.exp(UP.multiply(x, scale_lo))) if x else Decimal(1))
        lo.append(row_lo)
        hi.append(row_hi)
    return lo, hi


def float_bounds(decimal_lo, decimal_hi):
    lower = math.nextafter(float(decimal_lo), -math.inf)
    upper = math.nextafter(float(decimal_hi), math.inf)
    assert Decimal(lower) <= decimal_lo <= decimal_hi <= Decimal(upper)
    return lower, upper


def total_over(rows, idx, context):
    return [
        sum_decimal((row[i] for i in idx), context)
        for row in rows
    ]


def sum_decimal(values, context):
    total = Decimal(0)
    for value in values:
        total = context.add(total, value)
    return total


def dense_operands(d, weight_flo, weight_fhi, values):
    norm_lo = d.gate.positive_lo(d.iv.norm_bounds(values)[0] ** 2)
    rows = []
    for wlo, whi in zip(weight_flo, weight_fhi, strict=True):
        mass_lo = d.gate.pslo(wlo)
        mass_hi = d.gate.pshi(whi)
        energy_lo = d.gate.pslo(d.gate.positive_lo(wlo * norm_lo))
        left, right = d.gate.vector_sum(wlo, whi, values, values)
        rows.append((mass_lo, mass_hi, energy_lo, left, right))
    return rows


def check_shadows(d, emitted, checks, stops, marks, missed_pool, weights_flo, weights_fhi, dense):
    tallies = []
    for h, (j, x, certificate) in enumerate(zip(stops, emitted, checks, strict=True)):
        dlo, dhi, energy, v_left, v_right = dense[h]
        products = np.stack((dlo * x, dhi * x))
        rlo = d.iv.down(v_left - d.iv.up(products.max(axis=0)))
        rhi = d.iv.up(v_right - d.iv.down(products.min(axis=0)))
        rms = d.gate.upper_ratio(float(d.gate.box_norm(rlo, rhi)), dlo, energy)
        lower_hit = d.iv.down(weights_flo[h, :len(marks)] / d.issuer.ghi[j]) >= d.iv.up(marks)
        upper_hit = d.iv.up(weights_fhi[h, :len(marks)] / d.issuer.glo[j]) >= d.iv.down(marks)
        assert np.array_equal(lower_hit[missed_pool], upper_hit[missed_pool])
        omitted_hits = upper_hit & missed_pool
        ht = d.iv.positive_sum_bounds(np.maximum(weights_fhi[h, :len(marks)][omitted_hits], d.issuer.ghi[j]))[1]
        assert int(omitted_hits.sum()) == certificate["observed_missed_count"]
        assert int(omitted_hits.sum()) <= certificate["count_upper"]
        assert ht <= certificate["HT_upper"]
        assert rms < .05
        tallies.append(dict(missed=int(omitted_hits.sum()), HT_upper=float(ht), RMS_upper=rms))
    return tallies


def phases(producer, control, fresh, cal):
    original = producer / f"frozen-65536-{cal}"
    aligned = fresh / f"replay-{cal}"
    aligned_saved = control / f"65536-{cal}"
    for relative in aligned_saved.rglob("*"):
        if relative.is_file() and relative.name != "seed.dylib":
            assert (aligned / relative.relative_to(aligned_saved)).read_bytes() == relative.read_bytes(), relative
    for t in ("finite_root.py", "serve_root.py", "seed.c"):
        assert (aligned / "source" / t).read_bytes() == (producer / "packet" / t).read_bytes()
    source = (producer / "packet" / "native_input.py").read_text()
    old = "POSITIONS=(NOMINAL-448,NOMINAL-65)"
    new = "POSITIONS=(NOMINAL-448+127,NOMINAL-448+255)"
    assert source.count(old) == 1 and source.replace(old, new) == (aligned / "source/native_input.py").read_text()
    for path in original.glob("norm-*.bin"):
        assert path.read_bytes() == (aligned / path.name).read_bytes()
    for path in original.glob("append-*.bin"):
        assert path.read_bytes() == (aligned / path.name).read_bytes()
    for p, old_pos, new_pos in [(0, 65088, 65215), (1, 65471, 65343)]:
        for which, pos in [(original, old_pos), (aligned, new_pos)]:
            bank = which / f"physical-7000-{p}"
            kind = (bank / "run0.bin").read_bytes()
            assert len(kind) == 128 and struct.unpack_from("<4Q", kind) == (0, COLD, pos, 7768)
            rank = np.fromfile(bank / "rank.bin", dtype="<u2").astype(int)
            assert len(rank) == 7768 and np.all(np.diff(rank) > 0) and rank[-1] < COLD
            for h in range(4):
                header = (bank / f"header{h}.bin").read_bytes()
                coeff = (bank / f"coeff{h}.bin").read_bytes()
                assert len(header) == 69756 and len(coeff) == 2 * 65536
                label = f"K Li root finite characteristic f0 per phase {p}, head {h}, version 1"
                import hashlib
                assert header[-3168:] == hashlib.shake_256(label.encode()).digest(3168)
    return original, aligned


def profile(d, cal, folder, offset, m, n, q, k, v, chosen_dots, score_scale,
            independent_dots, decimal_weights, weights_flo, weights_fhi, dense, row, expected):
    phase = int(offset == 255)
    bank = folder / f"physical-7000-{phase}"
    rank = np.fromfile(bank / "rank.bin", dtype="<u2").astype(int)
    ids = np.r_[rank, np.arange(COLD, m)]
    retained = np.r_[ids, np.arange(m, n)]
    complement = np.ones(n, dtype=bool)
    complement[retained] = False
    complement_ids = np.flatnonzero(complement)
    assert len(complement_ids) == 57256 and complement_ids[-1] < COLD
    global_pivot = independent_dots.argmax(axis=1)
    local_pivot = retained[independent_dots[:, retained].argmax(axis=1)]
    assert np.array_equal(global_pivot, local_pivot)
    assert (independent_dots == independent_dots.max(axis=1, keepdims=True)).sum(axis=1).tolist() == [1] * 4
    chosen = d.raw_subset(q, k, ids, m, n)
    assert np.array_equal(chosen["winners"], local_pivot)
    assert np.array_equal(chosen["exact_dots"], independent_dots.max(axis=1).astype(object) << (266 + score_scale))

    dec_lo, dec_hi = decimal_weights
    mass_lo = total_over(dec_lo, complement_ids, DOWN)
    mass_hi = total_over(dec_hi, complement_ids, UP)
    tight = np.array([float_bounds(lo, hi) for lo, hi in zip(mass_lo, mass_hi, strict=True)])
    operand = d.iv.positive_sum_bounds(chosen_dots[:, complement])[1]
    assert np.all(tight[:, 1] <= operand) and np.all(operand < tight[:, 0] * (1 + 5.0e-10))
    assert operand.tolist() == expected["exact_total_upper_at_true_pivot"]
    assert list(global_pivot) == expected["true_pivot"] == expected["paid_pivot"]

    known_blob = (folder / f"norm-{m}.bin").read_bytes()
    vmax = struct.unpack_from("<d", known_blob)[0]
    seed = d.pr.ref.seed_for(("smollm3", "pg19", 65536, 17, 0, n - 1), 0)
    marks = d.pr.ref.ClockForest(d.pr.ref.dyadic_roots(m), seed).complete(m)
    assert sha256(marks.astype("<f8").tobytes()).hexdigest() == row["shared_mark_sha256"]
    receipt = read_json(folder / f"paid-{offset}.json")
    assert receipt["calibration"] == CALIBRATIONS[cal]
    assert receipt["phase"] == phase and receipt["pivot"] == local_pivot.tolist()
    assert receipt["raw_sealed_rows"] + n - m == len(retained)
    assert receipt["untouched_complement"] == len(complement_ids)
    assert receipt["input_frequencies"] == [65536] * 4
    assert receipt["service_domain_failure"] is None and not receipt["issued"]
    root_cap = np.array([x["cap"] for x in receipt["per_head"]])
    assert np.all(root_cap >= tight[:, 1])
    store = d.issuer.ValueStore(v, m)
    paid = d.issue(q, store, ids, m, n, chosen, root_cap, seed, vmax)
    assert not paid["issued"] and paid["reason"] == receipt["failed"]
    assert receipt["norm_B"] == 128 and receipt["baseline_K"] is None
    index_bytes = sum(round_up(x) for x in (
        (bank / "rank.bin").stat().st_size,
        *((bank / f"header{i}.bin").stat().st_size for i in range(4)),
        *((bank / f"coeff{i}.bin").stat().st_size for i in range(4)),
        128 * (1 + (m - COLD) // 128),
    ))
    assert receipt["attempted_query_K"] == index_bytes + 256 * len(retained)
    assert receipt["query_K"] == index_bytes + 256 * n
    assert receipt["query_V"] == 256 * n
    assert receipt["complete"]["sunk_index_B"] == index_bytes
    assert receipt["complete"]["earlier_raw_K_B"] == 256 * len(retained)
    assert receipt["complete"]["earlier_raw_V_B"] == 256 * (len(store.stored) + n - m)
    assert receipt["complete"]["remaining_raw_K_B"] == 256 * len(complement_ids)
    assert receipt["complete"]["remaining_raw_V_B"] + receipt["complete"]["earlier_raw_V_B"] == 256 * n

    variants = []
    for factor, expectation in zip(FACTORS, expected["variants"]):
        assert factor == expectation["slack"]
        cap = np.nextafter(factor * operand, np.inf)
        store = d.issuer.ValueStore(v, m)
        replay = d.issue(q, store, ids, m, n, chosen, cap, seed, vmax)
        assert replay["issued"] == expectation["issued"]
        summary = dict(factor=factor, issued=replay["issued"])
        if replay["issued"]:
            actual_hash = sha256(replay["words"].astype("<f4").tobytes()).hexdigest()
            assert replay["stops"] == expectation["stops"] and replay["values"] == expectation["V_B"]
            assert actual_hash == expectation["output_sha256"]
            shadows = check_shadows(d, replay["words"].astype(float), expectation["checks"],
                                     replay["stops"], marks, complement[:m], weights_flo, weights_fhi, dense)
            summary.update(stops=replay["stops"], checks=shadows, value_bytes=replay["values"], output_sha=actual_hash)
        else:
            assert replay["reason"] == expectation["reason"]
            assert replay["partial_stops"] == expectation["partial_stops"]
            summary.update(reason=replay["reason"], partial=replay["partial_stops"])
        variants.append(summary)

    assert not variants[-1]["issued"] and variants[-2]["issued"]
    for variant in variants[-2:]:
        store = d.issuer.ValueStore(v, m)
        replay = d.issue(q, store, ids, m, n, chosen, np.nextafter(variant["factor"] * tight[:, 1], np.inf), seed, vmax)
        assert replay["issued"] == variant["issued"]
        if replay["issued"]:
            assert replay["stops"] == variant["stops"]
            assert sha256(replay["words"].astype("<f4").tobytes()).hexdigest() == variant["output_sha"]
        else:
            assert replay["reason"] == variant["reason"] and replay["partial_stops"] == variant["partial"]

    return dict(offset=offset, calibration=cal, aligned=expected["aligned"], position=n - 1,
                global_pivot=global_pivot.tolist(), archive_read_only_exact_complement=operand.tolist(),
                independent_decimal_lower=[str(x) for x in mass_lo], independent_decimal_upper=[str(x) for x in mass_hi],
                paid_cap=root_cap.tolist(), paid_failed=paid["reason"], paid_partial_stops=paid.get("partial_stops"),
                paid_attempt_k=receipt["attempted_query_K"], paid_total_k=receipt["query_K"], paid_total_v=receipt["query_V"],
                split_k=row["split"]["query_K_B"], split_v=row["common"]["V_B"],
                dense_output_sha=receipt["complete"]["output_FP32_sha256"],
                dense_earlier_v=receipt["complete"]["earlier_raw_V_B"], variants=variants)


def round_up(size):
    return 128 * ((size + 127) // 128)


def main():
    parser = ArgumentParser(description=__doc__)
    for label in ("producer", "control", "fresh", "output"):
        parser.add_argument(label, type=Path)
    args = parser.parse_args()
    assert __debug__
    packet = args.producer / "packet"
    case = next(c for c in read_json(packet / "receipts/matched-seals.json")["cases"] if c["nominal"] == 65536)
    os.environ["K_ROOT_OUTPUT"] = str(args.producer / "frozen-65536-all")
    sys.path.insert(0, str(packet))
    import serve_root as fourier
    d = fourier.d
    d.setup(fourier.REPO)
    archive = fourier.RAW / "pg19-65536/layer_17.npz"
    assert digest(archive) == case["archive_sha256"] == fourier.CASE["archive_sha256"]
    with np.load(archive, allow_pickle=False) as z:
        k, v, query, positions = z["k"][:, 0], z["v"][:, 0], z["q"][:, :4], z["query_positions"]
    assert positions[[0, 127, 255, 383]].tolist() == [65088, 65215, 65343, 65471]
    inputs = {cal: phases(args.producer, args.control, args.fresh, cal) for cal in CALIBRATIONS}
    result = []
    for offset in (127, 255):
        n = int(positions[offset]) + 1
        m = (n - 64) // 128 * 128
        match = next(row for row in case["rows"] if row["offset"] == offset)
        assert (m, n) == (match["pool"], match["visible"])
        q = decode(query[offset])
        d0, scale = exact_dots(query[offset], k[:n])
        decimal_lo, decimal_hi = weights(d0, scale)
        weight_flo = np.nextafter(np.asarray(decimal_lo, dtype=float), -np.inf)
        weight_fhi = np.nextafter(np.asarray(decimal_hi, dtype=float), np.inf)
        dense = dense_operands(d, weight_flo, weight_fhi, decode(v[:n]))
        encoded_dots = d0.astype(object) << (266 + scale)
        repo_wu = d.iv.exp_bounds(*d.iv.shifted_dot_bounds(encoded_dots, encoded_dots.max(axis=1), WIDTH))[1]
        for cal, dirs in inputs.items():
            expected = next(r["profiles"] for r in read_json(args.control / f"grant-{cal}.json")["rows"] if r["offset"] == offset)
            for folder, receipt in zip(dirs, expected, strict=True):
                got = profile(d, cal, folder, offset, m, n, q, k[:n], v[:n], repo_wu, scale, d0,
                              (decimal_lo, decimal_hi), weight_flo, weight_fhi, dense, match, receipt)
                result.append(got)
                print(f"{cal} {offset} aligned={got['aligned']} paid={got['paid_failed']} "
                      f"paid_stops={got['paid_partial_stops']} last_grant={got['variants'][-2]['factor']} "
                      f"first_failure={got['variants'][-1]['factor']}", flush=True)
    args.output.write_text(json.dumps(dict(archive_sha256=digest(archive), rows=result), indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
