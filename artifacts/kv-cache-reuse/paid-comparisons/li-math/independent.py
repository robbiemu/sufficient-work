"""Run from the audited repository root with assertion-enabled Python 3.12."""
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, isqrt
from pathlib import Path
import re

if not __debug__:
    raise ValueError("Run with assertions enabled.")

PAIRS = (
    ("741491f4", "ffcb4aa5"),
    ("4f624cb1", "2fac8a11"),
    ("10f83de3", "492a4c08"),
    ("3a6182d0", "43809220"),
    ("b05c8c22", "120657ed"),
    ("40f82ab4", "0dfd102d"),
    ("fded66b9", "91e7f3ce"),
)
K = "6ff60e91-f7a4-4257-ba96-5232ea94e392"


def record(prefix):
    (path,) = Path("records").glob(f"{prefix}*.md")
    head = path.read_text().split("\n---\n", 1)[0].splitlines()
    assert f"id: {path.stem}" in head and f"question: {K}" in head
    refs = re.findall(r"^- path: (.+?)\n  sha256: ([0-9a-f]{64})$", "\n".join(head), re.M)
    assert len(refs) == sum(item.startswith("  sha256:") for item in head) > 0
    for filename, digest in refs:
        file = Path(filename)
        assert not file.is_absolute() and ".." not in file.parts
        assert sha256(file.read_bytes()).hexdigest() == digest, file
    return path.stem, head, len(refs)


def records():
    total = 0
    for subject, audit in PAIRS:
        result, first, m = record(subject)
        _, second, n = record(audit)
        assert "kind: result" in first and "kind: review" in second
        assert f"target: {result}" in second and f"criterion_revision: {K}" in second
        total += m + n
    print(len(PAIRS), "result and historical review pairs,", total, "artifact references verified")


def sqrt_above(x):
    scaled = x * 10**32
    result = F(isqrt(scaled.numerator // scaled.denominator) + 1, 10**16)
    assert result**2 > x
    return result


def bounds():
    error, eta, tail = F(1, 256), F(1, 512), F(1, 2**31)
    denom = (1 - eta) * (1 - error - tail)
    ratio = (error + 2 * eta + sqrt_above(tail)) / denom
    native = 2 * ratio + sqrt_above(F(1, 2**17))
    extended = 2 * (ratio + F(1, 1024)) + sqrt_above(F(1, 2**21))
    assert max(native, extended) < F(19, 1000)
    print("Error ceilings in ppm for native and extended outputs", ceil(10**6*native), ceil(10**6*extended))
    k = 2**18
    omega, z = F(33, 16*k), F(1, 1024)
    finite = 2*(F(1,75)+sqrt_above(omega)+z+z*z)/(F(3,4)-omega-z*z) + sqrt_above(F(1,2**17))
    assert finite < F(49,1000) and (16+75**2)*omega < F(45,1000)
    print("Finite grid error ceiling in ppm and group risk bound", ceil(finite*10**6), (16+75**2)*omega)


def boundaries():
    # Exact equal scores imply w=1 and every pool ID hits at the first default level.
    for n in (8, 256, 65536):
        window = tuple(range(1, n))
        reached_hits = set(range(1, n + 1)).difference(window)
        assert reached_hits == {n} and len(window) == n-1
        print("Rows, explicit window entries, first-level hits", n, len(window), len(reached_hits))

    # One head, no window, equal scores, every value e1. Every nonempty sample
    # has numerator = denominator * e1 exactly. An empty sample issues zero.
    n, k = 3 * 2**17, 2**18
    lower, upper = F(n, k), F(33*n, 32*k)
    assert 1 < lower <= upper < 2  # least power of two covering U/k is two
    assert 2**19 >= n and (2**19)//2 == 2**18
    failure_independent = F(1, 2)**n
    failure_common = F(1, 2)
    assert failure_independent < F(1, 20) < failure_common
    print(f"All-miss risk for iid versus common marks 2^(-{n}) versus {failure_common}")


if __name__ == "__main__":
    records()
    bounds()
    boundaries()
