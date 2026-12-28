"""Small synthetic cases for the numerical one-state packet implementation."""

from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "calibration"))
import native_sample as s


def walsh(n):
    return np.array([[(-1)**((i & j).bit_count()) for j in range(n)] for i in range(n)])


def public():
    for m, r, q in ((128, 128, None), (896, 32, 13), (4864, 64, 37)):
        block = np.ones((1, 1))
        if q:
            D = np.ones((q+1, q+1))
            for i in range(q):
                for j in range(q):
                    D[i+1, j+1] = 1 if pow(i-j, (q-1)//2, q) == 1 else -1
            np.fill_diagonal(D, 0)
            block = np.kron([[1, 1], [1, -1]], D) + np.kron([[1, -1], [-1, -1]], np.eye(q+1))
        # Apply the two factors in the opposite order to the production routine.
        x = (np.arange(3*m).reshape(3, m).T % 47) - 23.
        y = (walsh(r) @ x.reshape(r, -1)).reshape(r, len(block), 3)
        expected = (block @ y).reshape(m, 3)/np.sqrt(m)
        np.testing.assert_allclose(s.flat(x), expected, atol=1e-12, rtol=0)
        np.testing.assert_allclose(s.flat(expected), x, atol=1e-12, rtol=0)
    print("Independent tensor applications and inverse at all three heights passed")


class Draws:
    def random(self, shape):
        return np.broadcast_to(np.arange(128)/128, shape)


def scalars():
    count = 0
    for L in (16, 256):
        edge = L//2-1
        centers = np.arange(-8*edge, 8*edge+1)/8
        x = np.broadcast_to(centers[:, None], (len(centers), 128))
        labels = s.encode_scalar(x, L, Draws())
        # On this mesh both branch probabilities are multiples of 1/128.
        err = labels - (L-1)/2 - x
        assert set(labels.flat) == set(range(L)) and np.max(abs(err)) < 1.5
        assert np.all(err.sum(axis=1) == 0) and np.all((err*err).sum(axis=1) == 32)
        count += len(centers)
        # The standalone helper checks the translated center in binary64.
        outside = np.nextafter(float(edge), np.inf)
        assert outside/edge > 1 and outside+(L-1)/2 == L-1.5
        translated = [s.encode_scalar(np.full(128, v), L, Draws()) for v in (edge, outside, 0., 2.**-52)]
        assert np.array_equal(*translated[:2]) and np.array_equal(*translated[2:])
    print(count, "centers on the eighth-step mesh matched both moments in 128 exact bins")
    print("Binary64 confirmed loss of a tiny center and rounding back onto both positive box boundaries")


def sample():
    # Use two factorizations with paired column and row signs of the same exact product.
    m, i = 128, 9
    axes = np.eye(m, 64)
    C = 180*axes
    case = s.native.screen(dict(m=m, exponent=0, largest_column_sq=180**2,
                                frobenius_sq=[32*180**2]*2), "cubic")
    assert case["word"] == 32614 and case["step"] == "179/256"
    d = 179/256
    sigma = 16*d
    z = 180/(np.sqrt(2)*sigma) - 1
    loss = 128*sigma*(180/np.sqrt(2))
    bent = np.array([(-1)**((j & (j >> 1) & 21).bit_count()) for j in range(64)])
    assert np.all(abs(walsh(64) @ bent) == 8)

    def svd(signs):
        return axes*signs, np.full(64, 180.), np.diag(signs)

    def rng(stage):
        return np.random.default_rng([20261226, i, stage])

    with patch.object(np.linalg, "svd", return_value=svd(np.ones(64))):
        with patch.object(s, "encode", wraps=s.encode) as enc:
            primary = s.example(C, np.eye(m), C, case, i)
    with patch.object(np.linalg, "svd", return_value=svd(bent)):
        second = s.example(C, np.eye(m), C, case, i)
    for trial in (primary, second):
        assert trial["valid"] and trial["rank"] == 64
        np.testing.assert_allclose(trial["losses"], [loss, loss], rtol=1e-13)
    hi, lo = (v["fixed"][0] for v in (primary, second))
    assert lo < 1 < hi and np.isclose(hi, 8*lo)
    print("Paired SVD signs give all-plus weight ratios", f"{hi:.9f}", "and", f"{lo:.9f}",
          "with common expected loss", f"{loss:.6f}")

    assert enc.call_count == 1
    w, x, signs, word, pos = enc.call_args.args
    assert (word, pos) == (32614, i)
    H = walsh(64)*rng(9).choice([-1, 1], 64)/8
    assert np.array_equal(signs, rng(10).choice([-1, 1], m))
    O = walsh(m)*signs/np.sqrt(m)
    np.testing.assert_allclose(w, O @ axes @ H.T * np.sqrt(32*z), atol=1e-13, rtol=0)
    np.testing.assert_allclose(x, 180*H*np.sqrt(z/32)/(1+z), atol=1e-13, rtol=0)

    msg, a, b = s.encode(w, x, signs, word, i)
    assert len(msg) == 8210 and int.from_bytes(msg[:2], "little") == word
    assert int.from_bytes(msg[2:18], "little") == sum(1 << j for j, e in enumerate(signs) if e > 0)
    data = np.array([n for byte in msg[18:4114] for n in (byte % 16, byte // 16)]).reshape(m, 64)
    active = np.array(list(msg[4114:])).reshape(64, 64)
    for stage, center, labels, offset, step, result in ((11, w, data, 8, 1, a), (12, x/d, active, 128, d, b)):
        mid = np.floor(center+offset)
        gap = center+offset-mid
        u = rng(stage).random(center.shape)
        expected = np.where(u < (1-gap)**2/2, mid-1, np.where(1-u <= gap**2/2, mid+1, mid))
        assert np.array_equal(labels, expected)
        assert np.array_equal(result, (labels-offset+.5)*step)
    out, u, v = s.decode(m, msg)
    assert np.array_equal(u, a) and np.array_equal(v, b)
    ref = O.T @ (a @ b)
    np.testing.assert_allclose(out, ref, atol=1e-11, rtol=0)
    observed = [np.sum(y*y) for y in np.hsplit(ref-C, 2)]
    np.testing.assert_allclose(observed, primary["realized"], rtol=1e-13)
    for height, bad in ((m, msg[:-1]), (m, msg+b"x"), (64, msg), (896, msg)):
        try:
            s.decode(height, bad)
        except ValueError:
            continue
        raise AssertionError("bad packet accepted")
    print("Seed stages 9 through 12, all 8210 bytes, direct inverse, two losses and four rejections passed")

    class Ones:
        def choice(self, choices, size):
            return np.ones(size)

    with (patch.object(np.linalg, "svd", return_value=svd(np.ones(64))),
          patch.object(np.random, "default_rng", return_value=Ones()),
          patch.object(s, "encode", side_effect=AssertionError("encoded despite overload"))):
        failed = s.example(C, np.eye(m), C, case, i)
    assert not failed["valid"] and failed["reason"] == "attempts"
    assert len(failed["inner"]) == 1 and failed["outer"] == [hi]*32
    print("Forced all-plus draws exhausted all 32 outer attempts without encoding")


if __name__ == "__main__":
    public()
    scalars()
    sample()
