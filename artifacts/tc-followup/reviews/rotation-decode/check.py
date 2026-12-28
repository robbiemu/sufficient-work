"""Small local checks only. Run from the repository root with assertions."""
from fractions import Fraction
from hashlib import sha256
import gzip
import json
from math import isfinite, sqrt
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")

ROOT = Path("artifacts/tc-followup")
CAL = ROOT / "calibration"
sys.path.insert(0, str(CAL))
import rotate_sample as rs


def transform_matrix(m):
    rows = np.arange(m)[:, None]
    matrix = sqrt(2 / m) * np.cos(np.pi * rows * (np.arange(m) + .5) / m)
    matrix[0] = 1 / sqrt(m)
    return matrix


def packets():
    # A separate little-endian parser, with a different shift at each position.
    m = 16
    rng = np.random.default_rng(753)
    signs = rng.choice([-1, 1], m)
    words = rng.integers(0, 65536, size=(2, 64), dtype="<u2")
    u, v = (words.astype(float) * 2 - 65535) / 131072
    w = rng.integers(-15, 16, size=(m, 64)) / 2
    x = rng.integers(-255, 256, size=(64, 64)) * .75
    msg, _ = rs.encode(w, x, signs, 32896, None, words)
    assert int.from_bytes(msg[:2], "little") == 32896
    assert int.from_bytes(msg[2:4], "little") == sum(1 << i for i in range(m) if signs[i] > 0)
    assert msg[-256:] == words.tobytes()
    a = np.floor(w + u + .5)
    b = np.floor(x / 1.5 + v[:, None] + .5)
    assert all(int(z) % 16 == (msg[4+i//2] >> (4*(i%2))) & 15 for i, z in enumerate(a.flat))
    assert msg[516:-256] == bytes(int(z) % 256 for z in b.flat)
    W, X = a - u, (b - v[:, None]) * 1.5
    out, left, right = rs.decode(m, msg)
    assert np.array_equal(left, W) and np.array_equal(right, X)
    expected = signs[:, None] * (transform_matrix(m).T @ (W @ X))
    np.testing.assert_allclose(out, expected, rtol=0, atol=1e-10)
    for bad_m in (0, 15, 17):
        try:
            rs.decode(bad_m, msg)
        except ValueError:
            continue
        raise AssertionError("row count accepted")

    # Half-up for a positive and negative tie, finite midpoint shifts.
    tick = np.full((2, 64), 65535, dtype="<u2")
    w.fill(2.**-17)
    w[0, 1] -= 1
    msg, _ = rs.encode(w, x, signs, 32896, None, tick)
    assert msg[4] == 1
    # Strict interior, but the addition before the modulus can round upward.
    w.fill(np.nextafter(7.5, 0.))
    x.fill(np.nextafter(127.5, 0.))
    for offset in (0., 2.**-53):
        ext = (2.**-50 + offset, 2.**-46 + offset)
        msg, (a, b) = rs.encode(w, x, signs, 32768, ext)
        _, W, X = rs.decode(m, msg, ext)
        assert np.all(a < 8) and np.all(b < 128)
        assert np.all(a - W == 16) and np.all(b - X == 256)
    print("packet fields, direct cosine inverse, malformed shapes and ties passed")
    print("strict-interior binary64 example reproduced both full-period wraps")


def seed_check():
    # Known singular vectors up to signs. Build H directly from parity.
    i = 13
    s = np.arange(64, 0, -1, dtype=float)
    C = np.diag(s)
    case = rs.rotation.choose(64, 4096, [int(block @ block) for block in np.split(s, 2)])
    p = 64/12
    mu = np.sqrt(np.maximum(0, s / sqrt(2 * Fraction(case["sigma2"])) - 1))
    U = np.linalg.svd(C, full_matrices=False)[0]
    H = np.array([[(-1)**(a & b).bit_count() / 8 for a in range(64)] for b in range(64)])
    g = [np.random.default_rng([20261226, i, j]) for j in range(4)]
    R = H * g[0].choice([-1, 1], 64)
    signs = g[1].choice([-1, 1], 64)
    O = transform_matrix(64) * signs
    weight = O @ (U * (sqrt(p) * mu)) @ R.T
    inputs = R @ ((mu / (sqrt(p) * (1+mu**2)))[:, None] * (U.T @ C))
    with patch.object(rs, "encode", wraps=rs.encode) as encoder:
        result = rs.witness(C, np.eye(64), C, case, i)
    assert result["valid"] and len(result["inner"]) == len(result["outer"]) == 1
    assert encoder.call_count == 2
    for j, call in enumerate(encoder.call_args_list):
        w, x, signs_used, word, supplied, ticks = call.args
        np.testing.assert_allclose(w, weight, rtol=0, atol=5e-13)
        np.testing.assert_allclose(x, inputs, rtol=0, atol=5e-13)
        assert np.array_equal(signs_used, signs) and word == case["word"]
        if j == 0:
            assert ticks is None
            assert all(np.array_equal(z, g[2].random((64, 64)) - .5) for z in supplied)
        else:
            assert supplied is None
            assert np.array_equal(ticks, g[3].integers(0, 65536, (2, 64), dtype="<u2"))
    assert rs.witness(C, None, None, dict(case, available=False), i)["reason"] == "no header"
    # Deliberately undersized step, only to exercise rejection.
    big = (2**24) * np.eye(64)
    fail = rs.witness(big, np.eye(64), big, dict(case, step="1", word=32768), i)
    assert not fail["valid"] and fail["reason"] == "attempts"
    assert len(fail["inner"]) == len(fail["outer"]) == 32
    print("seed stages 0 to 3, absent header and 32-attempt guards passed")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def relative(x, y):
    assert len(x) == len(y) == 2
    assert all(isfinite(z) and z > 0 for z in [*x, *y])
    return max(abs(a-b)/b for a, b in zip(x, y, strict=True))


def archive():
    saved = json.loads((CAL / "rotation-sample.json").read_bytes())
    inputs = Path(__file__).with_name("inputs.sha256").read_text().splitlines()
    paths = [Path(line.split()[1]) for line in inputs]
    files = {p.name: digest(p) for p in paths}
    assert len(saved["code"]) == 19
    assert all(files[k] == v for k, v in saved["code"].items())
    keys = ("q_proj", "k_proj", "v_proj", "o_proj", "gate_proj", "up_proj", "down_proj")
    assert set(saved["rows"]) == set(map(str, range(14)))
    errors, guard, fixed, tests, packets, bits = [], [], [], [], [], []
    for offset, layer in enumerate((0, 12)):
        paths = (CAL / f"clipping/layer-{layer:02}.json.gz",
                 CAL / f"lattice-gram/gram-{layer:02}.json.gz",
                 CAL / f"rotated/bound-{layer:02}.json.gz")
        old, gram, bound = (json.loads(gzip.decompress(p.read_bytes())) for p in paths)
        src = saved["inputs"][str(layer)]
        ref = bound["inputs"]
        assert src["clip"] == digest(paths[0]) == ref["clip"] == gram["pin"]
        assert src["gram"] == digest(paths[1]) == ref["gram"]
        assert layer == ref["layer"] == old["number"] == gram["layer"]
        assert all(saved["code"][k] == v for k, v in gram["code"].items())
        assert all(files[k] == v for k, v in ref["code"].items())
        assert set(keys) == old["rows"].keys() == gram["data"].keys() == bound["results"].keys()
        for i, key in enumerate(keys, 7 * offset):
            row = saved["rows"][str(i)]
            data, rec, comparison = old["rows"][key], gram["data"][key], bound["results"][key]
            assert row["key"] == key and row["layer"] == layer and i == data["pos"] == rec["pos"]
            meta, z = data["lattice"], row["result"]
            case = rs.rotation.screen(meta)
            assert case == comparison["format"] and case["word"] == z["word"]
            assert comparison["trial"]["index"] == [64, 4, z["word"]]
            assert z["valid"] and len(z["inner"]) == len(z["outer"]) == 1
            guard.append([z["inner"][0], z["outer"][0]])
            fixed.append(z["fixed"])
            assert set(z["tests"]) == {"left", "right", "inverse", "product", "balance", "support"}
            tests.extend(z["tests"].values())
            bits.append([z[k]["bits"] for k in ("continuous", "finite")])
            total = 16 + 257 * meta["m"] + 32768
            assert bits[-1] == [total, total + 2048]
            for kind in ("continuous", "finite"):
                draw = z[kind]
                assert draw["wrap_errors"] == 0 and len(draw["losses"]) == 2
                assert all(isfinite(a) and a >= 0 for a in draw["losses"])
                packets.append(draw["residual"])

            # Separate right-singular-vector evaluation from the integer Gram.
            G = np.empty((64, 64))
            r, c = np.triu_indices(64)
            G[r, c] = G[c, r] = np.ldexp(np.asarray(rec["numerators"], float), rec["powers"])
            eig, V = np.linalg.eigh(G)
            assert eig[0] >= -1e-12 * eig[-1]
            s2 = float(Fraction(case["sigma2"]))
            h = np.maximum(1., np.sqrt(np.maximum(0., eig) / (2*s2)))
            mass = (V*V).reshape(2, 32, 64).sum(axis=1)
            loss = mass @ (eig/h) + s2 * sum(h)
            bias = mass @ (eig/h**2)
            num = comparison["trial"]["numeric"]
            assert num["equal_rank"] == z["rank"] == sum(h > 1)
            errors.append([relative(z["losses"], num["equal"]), relative(z["losses"], loss),
                           relative(z["bias"], bias), abs(sum(z["losses"])/2/z["support"]-1)])
    assert np.all((0 <= np.array(guard)) & (np.array(guard) <= 1))
    assert all(0 <= a < 1e-8 for a in tests + packets) and np.max(errors) < 1e-8
    print("14 matched header, code, layer, Gram, trial and rank records")
    print("max input and weight ratios", *np.max(guard, axis=0))
    print("all-positive weight failures", *np.flatnonzero(np.array(fixed)[:, 0] > 1))
    print("all-positive input failures", np.sum(np.array(fixed)[:, 1] > 1))
    print("max recorded center tests and packet residual", max(tests), max(packets))
    print("total bits continuous and finite", *np.sum(bits, axis=0))
    print("max saved pair error and saved support error", *np.max(errors, axis=0)[[0, 3]])
    print("max local Gram loss and bias errors", *np.max(errors, axis=0)[1:3])
    print("loss, bias and support comparisons passed relative tolerance 1e-8")


if __name__ == "__main__":
    packets()
    seed_check()
    archive()
