"""Finite Fourier endpoint tests. Run without -O so all checks are active."""

from math import isqrt

import numpy as np


def signs(m):
    return 1 - 2 * ((np.arange(1 << m)[:, None] >> np.arange(m)) & 1)


def skew(d):
    m = (d - 1) // 2
    right = signs(m)
    left = right * (-1) ** np.arange(1, m + 1)
    words = np.column_stack((np.ones(len(right), int), right, left[:, ::-1]))
    eps = np.max(abs(abs(np.fft.rfft(words, norm="ortho")) - 1), axis=1)
    return words[np.argmin(eps.round(12))]


def symmetric(p):
    assert p % 4 == 1 and all(p % j for j in range(2, isqrt(p) + 1))
    a = np.full(p, -1)
    a[np.arange(p) ** 2 % p] = 1
    chi = a.copy()
    chi[0] = 0
    candidates = np.flatnonzero(a[: (p + 1) // 2] < 0)
    k = (isqrt(p) - 1) // 4
    chosen = np.random.default_rng(0).choice(candidates, k, replace=False)
    a[chosen] = a[-chosen] = 1
    lam = np.fft.rfft(a, norm="ortho")
    polar = np.fft.irfft(lam / abs(lam), n=p, norm="ortho")
    assert np.max(abs(polar - chi - 1 / np.sqrt(p))) < 1e-10
    return a


def endpoints(a, lam, eps):
    d = len(a)
    unit = lam / abs(lam)
    base = lam / (1 + eps)
    delta = 1j * unit * np.sqrt(np.maximum(0, 1 - abs(base) ** 2))
    real = [0] if d % 2 else [0, d // 2]
    base[real], delta[real] = unit[real], 0
    if d <= 23:
        m = (d - 1) // 2
        trials = np.tile(base, (1 << m, 1))
        trials[:, 1:m + 1] += delta[1:m + 1] * signs(m)
        x = np.fft.irfft(trials, n=d, norm="ortho")
        if d == 5:
            assert np.all(np.sum(a * x <= 0, axis=1) == 1)
        return trials[np.argmin(np.max(abs(x - a), axis=1).round(10))]

    # Heuristic bit flips using the gradient of squared excess beyond one.
    rng = np.random.default_rng(0)
    s = rng.choice([-1, 1], size=len(lam))
    best = np.inf
    for _ in range(32):
        trial = base + delta * s
        err = np.fft.irfft(trial, n=d, norm="ortho") - a
        if np.max(abs(err)) < best:
            best, result = np.max(abs(err)), trial
        excess = err - np.clip(err, -1, 1)
        score = s * (np.fft.rfft(excess, norm="ortho") * delta.conj()).real
        eligible = score > (np.count_nonzero(excess) / d) * abs(delta) ** 2
        s[eligible & (rng.random(len(lam)) < 0.25)] *= -1
    return result


def test(a, pair=False):
    d = len(a)
    lam = np.fft.rfft(a, norm="ortho")
    eps = np.max(abs(abs(lam) - 1))
    assert eps < 1
    polar = lam / abs(lam)
    phase = endpoints(a, lam, eps)
    op = np.max(abs(phase - lam))
    assert op <= eps + 2 * np.sqrt(eps) / (1 + eps) + 1e-10
    print(f"{d:5} {eps:.4f} {op:.4f}", end="")
    for y, other in [(phase, phase), (polar, polar), (1 / lam.conj(), lam)]:
        x = np.fft.irfft(y, n=d, norm="ortho")
        recovered = np.fft.rfft(x, norm="ortho")
        assert np.max(abs(recovered - y)) < 1e-10
        assert np.max(abs(other.conj() * recovered - 1)) < 1e-10
        print(f" {np.max(abs(x-a)):.4f} {np.sum(x*a <= 1e-10):4}", end="")
    if d <= 23:
        indices = (np.arange(d)[:, None] - np.arange(d)) % d
        c = a[indices] / np.sqrt(d)
        q = np.fft.irfft(phase, n=d)[indices]
        left, _, right = np.linalg.svd(c)
        assert np.max(abs(q.T @ q - np.eye(d))) < 1e-10
        assert abs(np.linalg.norm(q - c, 2) - op) < 1e-10
        assert np.max(abs(np.fft.irfft(polar, n=d)[indices] - left @ right)) < 1e-10
        assert np.max(abs(np.fft.irfft(1 / lam.conj(), n=d)[indices] - np.linalg.inv(c.T))) < 1e-10
    if d == 4:
        c = a[indices]
        assert np.array_equal(c.T @ c, d * np.eye(d, dtype=int))
        assert np.array_equal(phase, lam)
        print()
        return

    # Choose the index before perturbation, then recompute the polar factor.
    u = np.fft.irfft(polar, n=d, norm="ortho")
    b = np.fft.irfft(polar**2, n=d)
    score = (u - a) ** 2 + b[2 * np.arange(d) % d] ** 2
    j = 1 + np.argmin(score[1:].round(12))
    changed = a.copy()
    changed[j] *= -1
    if pair:
        changed[-j] *= -1
    y = np.fft.rfft(changed, norm="ortho")
    eps2 = np.max(abs(abs(y) - 1))
    assert eps2 < 1 and eps2 <= eps + (4 if pair else 2) / np.sqrt(d) + 1e-10
    u2 = np.fft.irfft(y / abs(y), n=d, norm="ortho")
    print(f" {j:2} {eps2:.4f} {u2[j]:7.4f}")


if __name__ == "__main__":
    print("    d    eps     op    E_Q  bad    E_U  bad    E_D  bad  j   eps'     u'j")
    test(np.array([1, 1, 1, -1]))
    for d in range(3, 24, 2):
        test(skew(d), pair=True)
    word = 0x4A3500296E72D94CCF9C364782ABF20E
    test(np.array([1 - 2 * ((word >> j) & 1) for j in range(128)]))
    for p in [61, 509, 4093, 32749]:
        test(symmetric(p))
