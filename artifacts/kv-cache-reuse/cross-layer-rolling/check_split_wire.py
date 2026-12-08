"""Check physical split values against complete records and independent values."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import file_digest
import json
from pathlib import Path
import sys

import numpy as np

import greedy_baselines as base
from growing_wire import Values
from split_values import METADATA, TILE, SplitValues


sys.path.insert(0, str(Path(__file__).resolve().with_name("controls")))
from deflate_control import seal_records


def cast(values):
    return (values.astype("<f4").view("<u4") >> 16).astype("<u2")


def as_int(value):
    numerator, denominator = float(value).as_integer_ratio()
    unit = 1 << 150
    assert unit % denominator == 0
    return numerator * (unit // denominator)


def exact_bound_check(raw, full, coarse, fields):
    center, gamma, sigma, energy, full_error = fields
    units = 1 << 150
    original = np.asarray([as_int(x) for x in raw.flat], dtype=object).reshape(raw.shape)
    exact_full = np.asarray([as_int(x) for x in full.flat], dtype=object).reshape(full.shape)
    exact_coarse = np.asarray([as_int(x) for x in coarse.flat], dtype=object).reshape(coarse.shape)
    for r, f, e, eta in zip(original, exact_full, energy, full_error):
        assert Fraction(float(e)) * units**2 <= sum(int(x) ** 2 for x in r)
        if np.isfinite(eta):
            assert sum(int(x) ** 2 for x in r - f) <= (Fraction(float(eta)) * units) ** 2
    error = original - exact_coarse
    sums = error.sum(axis=0)
    centered = TILE * error - sums
    delta = sums - TILE * np.asarray([as_int(x) for x in center], dtype=object)
    assert sum(int(x) ** 2 for x in delta) <= (Fraction(gamma) * TILE * units) ** 2
    probes = np.vstack((np.eye(TILE, dtype=int), np.random.default_rng(19).integers(-8, 9, (8, TILE))))
    for probe, result in zip(probes, (centered.T @ probes.astype(object).T).T):
        assert sum(int(x) ** 2 for x in result) <= (Fraction(sigma) * TILE * units) ** 2 * int(probe @ probe)


def check_synthetic():
    rng = np.random.default_rng(42)
    values = np.zeros((3 * TILE, TILE), dtype=float)
    values[32:64] = rng.normal(size=(32, TILE))
    values[64:TILE, :50] = .02
    values[64:TILE, 0] = 1.
    values[TILE:2 * TILE] = rng.normal(size=(TILE, TILE))
    words = cast(values)
    words[0, 0], words[0, 1], words[0, 2], words[1, 2] = 0x7f7f, 0x0001, 0x8001, 0x8000
    words[32, 0], words[32, 1] = 0x7f7f, 0x7e82
    words[32, 2:38] = 0x7e93
    words[33, :20] = 0x0001
    raw = base.li.decode(words)
    widths, reference = base.encode(raw, .049)
    assert set(widths) >= {4, 6, 8}
    for compress in (False, True):
        tape = SplitValues(compress=compress)
        tape.append(words[:TILE])
        tape.append(words[TILE:])
        assert tape.pool == 3 * TILE
        assert len(tape.directory()) == tape.directory_bytes
        for tile in range(3):
            at = slice(tile * TILE, (tile + 1) * TILE)
            full, coarse = tape.decode(tile, False), tape.decode(tile, True)
            assert np.array_equal(full.view("u8"), reference[at].view("u8"))
            wanted = full.copy()
            for width in (6, 8):
                rows = widths[at] == width
                row = raw[at][rows]
                codes, scales = base.quantize(row, np.abs(row).max(1), width)
                step = 1 << (width - 4)
                wanted[rows] = (
                    np.where(codes < 0, -1., 1.) * (np.abs(codes) // step * step + (step - 1) / 2)
                ) * scales[:, None]
            assert np.array_equal(coarse.view("u8"), wanted.view("u8"))
            exact_bound_check(raw[at], full, coarse, tape.get_fields(tile))
        assert tape.suffix_bytes(2) == 0
        expected_coarse = tape.decode(0, True)
        suffix, tape._suffix = tape._suffix, None
        assert np.array_equal(tape.decode(0, True), expected_coarse)
        tape._suffix = suffix
        assert sum(tape.prefix_bytes(t) for t in range(3)) == tape.prefix_payload_bytes
        assert sum(tape.suffix_bytes(t) for t in range(3)) == tape.suffix_payload_bytes
        assert sum(tape.metadata_bytes(t) for t in range(3)) == tape.metadata_payload_bytes
        print("synthetic", compress, dict(zip(*np.unique(widths, return_counts=True))), flush=True)
    raw_tape = SplitValues(tolerance=0., compress=True)
    raw_tape.append(words[TILE:2 * TILE])
    bits, decoded = base.encode(raw[TILE:2 * TILE], 0.)
    assert np.all(bits == 16)
    assert np.array_equal(raw_tape.decode(0, True).view("u8"), decoded.view("u8"))
    assert np.array_equal(raw_tape.decode(0, False).view("u8"), decoded.view("u8"))


def check_native(source):
    capture = source.parent
    manifest = json.loads((capture / "manifest.json").read_bytes())
    with source.open("rb") as f:
        assert file_digest(f, "sha256").hexdigest() == manifest["layer_file_sha256"][source.name]
    with np.load(source, allow_pickle=False) as data:
        words = data["v"]
        pool = int((data["query_positions"][-1] + 1 - 64) // TILE * TILE)
    for group in range(2):
        tape = SplitValues(compress=True)
        tape.append(words[:TILE, group])
        tape.append(words[TILE:pool, group])
        original = Values(.049)
        full, widths = original.append(words[:pool, group])
        baseline = seal_records(original.stream, original.entries)
        assert [tape.base_record_bytes(t) for t in range(pool // TILE)] == baseline.tolist()
        rng = np.random.default_rng(18)
        weights = np.vstack((np.ones((1, TILE)), rng.lognormal(0., 4., (8, TILE))))
        z = weights.sum(axis=1)
        residual_weights = np.linalg.norm(weights - z[:, None] / TILE, axis=1)
        coarse_bytes = []
        for tile in range(pool // TILE):
            at = slice(tile * TILE, (tile + 1) * TILE)
            assert np.array_equal(tape.decode(tile, False).view("u8"), full[at].view("u8"))
            raw = base.li.decode(words[at, group])
            coarse = tape.decode(tile, True)
            center, gamma, sigma, energy, full_error = tape.get_fields(tile)
            error = raw - coarse
            assert np.linalg.norm(error.mean(axis=0) - center) <= gamma
            assert (np.linalg.norm(weights @ (error - center), axis=1) <= z * gamma + residual_weights * sigma + 1e-10).all()
            assert (energy <= np.einsum("nk,nk->n", raw, raw)).all()
            assert (full_error >= np.linalg.norm(raw - full[at], axis=1)).all()
            if tile in (0, pool // TILE - 1):
                assert np.linalg.norm(error - error.mean(axis=0), ord=2) <= sigma
                exact_bound_check(raw, full[at], coarse, tape.get_fields(tile))
            coarse_bytes.append(tape.prefix_bytes(tile))
        print(capture.name, source.name, group, pool // TILE, dict(zip(*np.unique(widths, return_counts=True))),
              int(baseline.sum()), sum(coarse_bytes), tape.suffix_payload_bytes, tape.metadata_payload_bytes,
              tape.directory_bytes, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="*")
    args = parser.parse_args()
    check_synthetic()
    for source in args.source:
        check_native(source)
