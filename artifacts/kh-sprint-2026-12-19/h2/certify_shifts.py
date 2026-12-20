"""Check the ideal real conditional shift choices on the frozen FP32 inputs.

Use a single CPU thread on Spark. See calibration.md for the error proof.
This is a post-fit check, separate from all calibration timers.
"""

import argparse
from fractions import Fraction
import json
from math import factorial
from pathlib import Path
import platform

from check_calibration import CAPTURE, FIT, digest, np, require

MARGIN_BITS = 20
TERMS = 28


def log_bounds(x):
    """Bound log(x) on [1,2] using the first 32 odd powers of (x-1)/(x+1)."""
    require(1 <= x <= 2, "log argument")
    t = (x - 1) / (x + 1)
    lower = 2 * sum(t**j / j for j in range(1, 65, 2))
    return lower, lower + 2 * t**65 / (65 * (1 - t * t))


def temperature_sq(count):
    size = 2 * 128 * count
    k = size.bit_length() - 1
    two = log_bounds(Fraction(2))
    part = log_bounds(Fraction(size, 1 << k))
    lo, hi = (2 * (k * a + b) for a, b in zip(two, part))
    value = float(lo)
    exact = Fraction(value)
    require(1 < lo <= hi < 36, "temperature range")
    require(max(abs(lo - exact), abs(hi - exact)) < Fraction(1, 1 << 40), "log enclosure")
    return value


def moments(y, energy, temp):
    """Approximate cosh(sqrt(temp)*y/sqrt(energy)) with elementary arithmetic."""
    z = ((y * y) / energy[:, None]) * temp / 64
    require(np.isfinite(z).all() and z.min() >= 0 and z.max() <= 49, "Taylor argument")
    value = np.ones_like(z)
    for k in range(TERMS, 0, -1):
        value *= z
        value /= (2 * k) * (2 * k - 1)
        value += 1
    for _ in range(3):
        value *= value
        value *= 2
        value -= 1
    require(np.all(value >= 1) and np.isfinite(value).all(), "moment")
    return value


def shift(left, right, outside, start, decisions):
    count, width = left.shape
    k, cells = 0, 2
    while cells <= width:
        a = left.reshape(count, cells, -1).sum(axis=2) * outside[:, None]
        b = right.reshape(count, cells, -1).sum(axis=2)
        k *= 2
        q = np.arange(cells)
        even, odd = [float((a * b[:, q ^ (k + bit)]).sum()) for bit in (0, 1)]
        small, large = min(even, odd), max(even, odd)
        require(0 < small and np.isfinite(large), "invalid totals")
        require(
            (2**MARGIN_BITS + 1) * Fraction(small) < 2**MARGIN_BITS * Fraction(large),
            f"uncertain branch at {start}, width {width}, cells {cells}",
        )
        decisions.append([start, width, cells, k, even.hex(), odd.hex()])
        k += int(odd < even)
        cells *= 2
    return k


def certify(rows):
    n, width = rows.shape
    require(width == 128 and 1 <= n <= 80640 and rows.dtype == np.float32, "shape")
    temp = temperature_sq(n)
    x = rows.astype(np.float64)
    energy = (x * x).sum(axis=1)
    require(np.isfinite(energy).all() and energy.min() >= 0, "energy")
    energy[energy == 0] = 1
    signs = np.ones(width, dtype=np.int32)
    decisions = []

    def block(y):
        a = moments(y, energy, temp)
        return y, a, a.sum(axis=1) / y.shape[1]

    # Width-one shifts are forced. Keep the raw, unscaled Walsh values.
    current = [
        block(np.stack([x[:, j] + x[:, j + 1], x[:, j] - x[:, j + 1]], axis=1))
        for j in range(0, width, 2)
    ]
    while len(current) >= 2:
        merged = []
        for i in range(0, len(current), 2):
            left, a, _ = current[i]
            right, b, _ = current[i + 1]
            width = left.shape[1]
            start = width * i
            outside = np.ones(n)
            for _, _, factor in merged + current[i + 2 :]:
                outside *= factor
            k = shift(a, b, outside, start, decisions)
            for j in range(width):
                if (j & k).bit_count() % 2:
                    signs[start + width + j] *= -1
            if len(current) > 2:
                z = right[:, np.arange(width) ^ k]
                merged.append(block(np.concatenate((left + z, left - z), axis=1)))
        current = merged
    require(len(decisions) == 120, "prefix count")
    return dict(
        groups=n,
        temperature_sq_hex=temp.hex(),
        branches=decisions,
        mask="".join("+" if x == 1 else "-" for x in signs),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bank", type=Path)
    parser.add_argument("fit", type=Path)
    args = parser.parse_args()
    manifest = args.bank / "capture.json"
    require(digest(manifest) == CAPTURE and digest(args.fit) == FIT, "archive pins")
    require(np.finfo(np.float64).eps == 2**-52, "binary64")
    require(factorial(2 * TERMS + 2) > 7 ** (2 * TERMS + 2) * 2**90, "Taylor remainder")
    meta, fit = json.loads(manifest.read_text()), json.loads(args.fit.read_text())
    result = {}
    for name, sites in [("mlp", [1, 3]), ("attention", [0, 2])]:
        data = []
        for i in sites:
            key = f"cal{i}"
            path = args.bank / (key + ".npy")
            require(digest(path) == meta["arrays"][key]["sha256"], key)
            data.append(np.load(path, allow_pickle=False).reshape(-1, 128))
        out = certify(np.concatenate(data))
        f = fit["banks"][name]
        trials = f["pilots"] + sum(f["trials"].values(), [])
        require({out["mask"]} == {t["mask"] for t in trials if t["arm"] == "dyadic"}, name)
        result[name] = out
    print(
        json.dumps(
            dict(
                python=platform.python_version(),
                numpy=np.__version__,
                checker=digest(Path(__file__)),
                capture=CAPTURE,
                fit=FIT,
                margin_bits=MARGIN_BITS,
                banks=result,
            ),
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
