"""Small synthetic checks for the two-byte shift law. No archived matrices."""
from fractions import Fraction as F
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "calibration"))
import finite_sample as s
from finite_shifts import choose


def shifts(byte):
    # Binary polynomial multiplication reduced modulo z^2 + z + 1.
    out = []
    for i in range(64):
        h = byte & 3
        for j in range(3):
            c = (byte >> (2*j+2)) & 3
            z = (i >> (2*j)) & 3
            product = (c if z & 1 else 0) ^ (2*c if z & 2 else 0)
            h ^= product ^ (7 if product & 4 else 0)
        out.append(h)
    return np.array(out)


def scalar():
    assert np.array_equal(s.SHIFT, np.stack([shifts(j) for j in range(256)]))
    for L in (16, 256):
        M = (L-1)/2
        K = np.arange(4*(L-1) + 1)
        x = np.clip(K/4 - M, -M + .125, M - .125)
        draws = np.full(len(x), .5)
        draws[0] = 0.
        for h in range(4):
            labels, decoded = s.code(x, h, L, Fixed(draws))
            nearest = np.rint((K - h + 1.5)/4)
            assert np.array_equal(labels, nearest) and set(labels) == set(range(L))
            assert np.array_equal(decoded, nearest - M + (h-1.5)/4)
        try:
            s.code(np.array([np.nextafter(M-.125, M)]), 0, L, Fixed(draws))
        except AssertionError:
            pass
        else:
            raise AssertionError("out-of-box center passed")
    print("256 affine words and all 4328 mesh and shift pairs matched")

    # The eight equiprobable bins exactly partition the three branches at zero.
    h = np.arange(4)[None, :]
    draws = np.broadcast_to((np.arange(8)[:, None]+.5)/8, (8, 4))
    tiny = 2.**-52
    assert 7.5 + tiny == 7.5
    a, b = [s.code(np.full((8, 4), x), h, 16, Fixed(draws)) for x in (0., tiny)]
    assert np.array_equal(a, b) and b[1].mean() == 0 and (b[1]**2).mean() == 3/32
    print("binary64 at 2^-52 reproduced the zero-center distribution")


class Fixed:
    def __init__(self, draws):
        self.draws = draws

    def random(self, shape):
        assert self.draws.shape == shape
        return self.draws


def synthetic():
    i = 9
    def rng(j):
        return np.random.default_rng([20261226, i, j])
    scale = np.arange(64, 0, -1, dtype=float)
    C = np.diag(scale)
    E = [int(z @ z) for z in np.split(scale, 2)]
    case = choose(64, 64**2, E, 4)
    with patch.object(s, "encode", wraps=s.encode) as encoder:
        result = s.example(C, np.eye(64), C, case, i)
    assert result["valid"] and len(result["inner"]) == len(result["outer"]) == 1
    assert encoder.call_count == 1
    w, x, signs, word, pos = encoder.call_args.args
    assert pos == i and word == case["word"] and np.array_equal(signs, rng(5).choice([-1, 1], 64))
    d = (256 + word % 256) * 2.**(word//256-136)
    assert d == float(F(case["step"]))
    z = np.maximum(scale/np.sqrt(2*float(F(case["sigma2"]))) - 1, 0)
    H = np.array([[(-1)**((a & b).bit_count())/8 for b in range(64)] for a in range(64)])
    H *= rng(4).choice([-1, 1], 64)
    D = np.cos(np.pi * np.outer(np.arange(64), np.arange(64)+.5)/64)/np.sqrt(32)
    D[0] = 1/8
    O = D * signs
    U = np.linalg.svd(C, full_matrices=False)[0]
    np.testing.assert_allclose(w, O @ (U*np.sqrt(6*z)) @ H.T, atol=2e-13, rtol=0)
    np.testing.assert_allclose(x, H @ ((np.sqrt(z/6)/(1+z))[:, None]*(U.T @ C)), atol=2e-13, rtol=0)

    msg, a, b = s.encode(w, x, signs, word, i)
    seeds = rng(6).integers(0, 256, 2, dtype=np.uint8)
    assert len(msg) == 4+8+2048+4096 and msg[:2] == word.to_bytes(2, "little")
    assert msg[2:4] == bytes(seeds) and int.from_bytes(msg[4:12], "little") == sum(
        1 << k for k, v in enumerate(signs) if v > 0)
    labels = np.array([v for q in msg[12:2060] for v in (q & 15, q >> 4)]).reshape(64, 64)
    data = np.array(list(msg[2060:])).reshape(64, 64)
    for stage, center, recorded, offset, M, unit, decoded in (
            (7, w, labels, shifts(msg[2])[None, :], 7.5, 1, a),
            (8, x/d, data, shifts(msg[3])[:, None], 127.5, d, b)):
        mesh = 4*(center + M)
        j = np.floor(mesh+.5)
        f = mesh-j
        t = rng(stage).random(center.shape)
        K = j + np.where(t < (.5-f)**2/2, -1, np.where(t >= 1-(.5+f)**2/2, 1, 0))
        r = (offset-1.5)/4
        assert np.array_equal(recorded, np.rint(K/4-r))
        assert np.array_equal(decoded, (recorded-M+r)*unit)
    out, u, v = s.decode(64, msg)
    assert np.array_equal(u, a) and np.array_equal(v, b)
    np.testing.assert_allclose(out, O.T @ (a @ b), atol=1e-11, rtol=0)
    assert np.allclose(result["realized"], [np.sum(y*y) for y in np.hsplit(out-C, 2)])
    print("seed stages 4 through 8, little-endian fields, direct cosine inverse and both losses matched")


if __name__ == "__main__":
    scalar()
    synthetic()
