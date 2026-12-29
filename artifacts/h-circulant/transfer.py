"""A retrospective replacement of the W1A4 transform, with a per-row oracle."""

from itertools import product

import bench as b  # Limits numerical thread counts.
import numpy as np
import phase


def count_xor(n):
    d = 1 << n
    j = np.arange(d)
    hits = 0
    for i in range(d):
        zero = ((-i) % d) ^ ((j - i) % d) ^ (((i ^ j) - i) % d)
        hits += np.count_nonzero(zero == 0)
    b.require(hits == 2 * n * d, "XOR count")


def errors(raw, weight):
    # x and its reference are in units of 1/2240. Both operators carry sqrt(d).
    peak = np.max(abs(raw), axis=1)
    dot = b.codes(raw, peak) @ weight
    return (1 + peak * dot / (70 * b.N))**2  # Reference is -9.


def trial(name, matrix, mask, rows, triples):
    d = b.N
    if name == "sign":
        weight = np.sign(np.linalg.solve(matrix.T, d * np.eye(d)[0]))
    else:
        b.require(np.max(abs(matrix.T @ matrix - d * np.eye(d))) < 1e-10, "Gram")
        weight = np.sign(matrix[:, 0])
    b.require(np.all(abs(weight) == 1), "binary levels")
    fitted = errors((rows * mask) @ matrix.T * mask[0], weight)
    i, j, k = np.asarray(triples).T
    z = -9 * matrix[:, 0]
    a, b1, c = 700 * matrix[:, i].T, 700 * matrix[:, j].T, 840 * matrix[:, k].T
    best = np.full(len(i), np.inf)
    for s, t, u in product((-1, 1), repeat=3):
        best = np.minimum(best, errors(z + s*a + t*b1 + u*c, weight))
    b.require(np.all(best <= fitted + 1e-10), "local oracle")
    for who, values in (("fit", fitted), ("oracle", best)):
        print(f"{name:8} {who:6} mean {np.mean(values):.9g} max {np.max(values):.9g}"
              f" severe {sum(values > .01):4} small {sum(values <= 2e-5):4}")
    return int(sum(fitted > .01)), int(sum(best > .01))


def main():
    for n in range(1, 11):
        count_xor(n)
    calibration, test = b.split()
    mask = b.solve(b.operands(calibration)[0])
    rows, _ = b.operands(test)
    raw = b.transform("C")
    a = raw[:, 0]
    lam = np.fft.rfft(a, norm="ortho")
    endpoints = phase.endpoints(a, lam, np.max(abs(abs(lam) - 1)))
    idx = np.arange(b.N)
    matrices = {"sign": raw}
    for name, spectrum in (("polar", lam / abs(lam)), ("endpoint", endpoints)):
        col = np.fft.irfft(spectrum, n=b.N, norm="ortho")
        matrices[name] = col[(idx[:, None] - idx) % b.N]
    counts = [trial(name, matrix, mask, rows, test) for name, matrix in matrices.items()]
    b.require(counts == [(0, 0), (5297, 4158), (5460, 5206)], "transfer boundary")


if __name__ == "__main__":
    main()
