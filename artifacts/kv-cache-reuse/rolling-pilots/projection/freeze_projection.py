"""Freeze the one-line PCA cap using the distinct 32K PG-19 training book."""
import argparse
import hashlib
import json
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS",
            "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

D, R, LEAF, SEAL, LINE = 128, 31, 16, 128, 128
TRAIN_SHA = "aa807338df6f228e75a8b42f13d62bb872dad3c8db55763de18ed97c54b22563"
TEST_SHA = "539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495"
REVISION = "0fe489fd2f3bea791e9d3ffec4b6efe502b0a82a"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save_json(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def decode(words):
    return (words.astype("<u4") << 16).view("<f4").astype(np.float64)


def fit(raw, output, plan):
    assert digest(raw) == TRAIN_SHA
    manifest = json.loads(raw.with_name("manifest.json").read_bytes())
    assert manifest["layer_file_sha256"][raw.name] == TRAIN_SHA
    assert manifest["nominal_context"] == 32768 and manifest["model_key"] == "smollm3"
    assert manifest["source_utf8_sha256"] == "f2f9d8771c2d07a2f669daf07311340413b93c3340feeaaf1457d00c7cbe28c1"
    with np.load(raw, allow_pickle=False) as packed:
        words = packed["q"][:, :4, :]
    assert words.shape == (384, 4, D) and words.dtype == np.uint16
    q = decode(words).reshape(-1, D)
    energy, directions = np.linalg.eigh(q.T @ q)
    basis = directions[:, -1:-R-1:-1].copy()
    # Fix the otherwise arbitrary eigenvector signs before rounding.
    for col in basis.T:
        if col[np.argmax(np.abs(col))] < 0:
            col *= -1
    integer = np.rint(basis * (1 << 14)).astype("<i2")
    out = integer.astype("f8") / (1 << 14)
    assert np.linalg.matrix_rank(out) == R
    output.mkdir(parents=True, exist_ok=True)
    (output / "basis.i16").write_bytes(integer.tobytes())
    save_json(output / "freeze.json", dict(
        revision=REVISION, train_raw_sha256=digest(raw), test_raw_sha256=TEST_SHA,
        train_manifest_sha256=digest(raw.with_name("manifest.json")), train_book=55871,
        test_book=37702, training_q_words_sha256=hashlib.sha256(words.astype("<u2").tobytes()).hexdigest(),
        fit_source_sha256=digest(Path(__file__)), protocol_sha256=digest(plan),
        numpy_version=np.__version__, rank=R, dimension=D, leaf_rows=LEAF, seal_rows=SEAL,
        basis_format="128 by 31 row-major little-endian int16, unit 2^-14",
        basis_B=integer.nbytes, basis_sha256=digest(output / "basis.i16"),
        train_uncentered_PCA_energy_fraction=float(np.sum(energy[-R:]) / np.sum(energy)),
        rounded_gram_error_spectral_norm=float(np.linalg.norm(out.T @ out - np.eye(R), ord=2))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("raw", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    fit(args.raw, args.output, Path(__file__).with_name("protocol.md"))
