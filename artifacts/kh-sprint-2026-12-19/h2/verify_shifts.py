"""Reconstruct the signs from the saved comparison totals without model inputs.

Requires only the Python standard library. Checking that these are the totals
for the pinned FP32 inputs additionally requires rerunning certify_shifts.py.
"""

from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import chain
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(file):
    return sha256((HERE / file).read_bytes()).hexdigest()


def shifts_from_mask(mask):
    # Undo the ancestor characters first. Before a merge, each child mask
    # is positive at the zero and power-of-two indices within that child.
    raw = [int(s == "-") for s in mask]
    shifts = {}
    for width in [64, 32, 16, 8, 4, 2]:
        for start in range(0, 128, 2 * width):
            right = start + width
            k = sum(raw[right + (1 << i)] << i for i in range(width.bit_length() - 1))
            shifts[start, width] = k
            for j in range(width):
                raw[right + j] ^= (j & k).bit_count() % 2
    require(not any(raw), "residual character")
    return shifts


def replay(rows, mask):
    require(len(rows) == 120 and len(mask) == 128 and set(mask) <= {"+", "-"}, "sizes")
    inverse = shifts_from_mask(mask)
    it = iter(rows)
    last, old_width = None, 1
    worst = Fraction(0)
    signs = [1] * 128
    gaps = []
    for n in (2, 4, 8, 16, 32, 64):
        for j in range(0, 128, 2 * n):
            shift = 0
            for level in range(1, n.bit_length()):
                start, width, cells, first, x, y = next(it)
                require((j, n, 1 << level, 2 * shift) == (start, width, cells, first), "order")
                x, y = Fraction(float.fromhex(x)), Fraction(float.fromhex(y))
                require(x > 0 and y > 0, "positive")
                if last is not None:
                    # Sum the two child scores to recover the previous score.
                    # At a new merge, convert the preceding full shift to a
                    # normalized potential, then clear the two mean divisors.
                    expected = last * n * n / old_width if cells == 2 else last
                    error = abs((x + y) / expected - 1)
                    require(error < Fraction(1, 1 << 20), "inconsistent conditional totals")
                    worst = max(worst, error)
                last, old_width = min(x, y), n
                ratio = max(x, y) / min(x, y) - 1
                require(ratio > Fraction(1, 1 << 20), "insufficient margin")
                gaps.append(ratio)
                shift = 2 * shift + int(y < x)
            require(shift == inverse[j, n], "inverse shift")
            for index in range(n):
                if (index & shift).bit_count() % 2:
                    signs[j + n + index] *= -1
    return "".join("+" if s == 1 else "-" for s in signs), min(gaps), worst


def check_rejection(branches, mask):
    # A trailing JSON null used to be mistaken for the end of the list.
    # A uniformly scaled pair still has the same direction and relative gap.
    rescaled = [row[:] for row in branches]
    for j in (4, 5):
        rescaled[1][j] = (2 * float.fromhex(rescaled[1][j])).hex()
    for bad, reason in [
        (branches + [None], "sizes"),
        (rescaled, "inconsistent conditional totals"),
    ]:
        try:
            replay(bad, mask)
        except ValueError as exc:
            require(str(exc) == reason, "unexpected rejection")
        else:
            raise ValueError("malformed branches accepted")


def main():
    proof, direct, fit = [
        json.loads((HERE / f).read_text()) for f in ("shifts.json", "calibration.json", "fit.json")
    ]
    for result, checker in [(proof, "certify_shifts.py"), (direct, "check_calibration.py")]:
        require(result["capture"] == fit["capture"] == digest("capture.json"), "capture")
        require(result["fit"] == digest("fit.json") and result["checker"] == digest(checker), "pin")
    require(proof["margin_bits"] == 20 and direct["passed"], "certificate status")
    for name, groups, limit in [("mlp", 80640, 34), ("attention", 13824, 31)]:
        p, d, bank = (f["banks"][name] for f in (proof, direct, fit))
        require(p["groups"] == d["groups"] == groups and d["shift_bits"] == 120, "groups")
        with localcontext() as ctx:
            ctx.prec = 90
            theta = 2 * Decimal(256 * groups).ln()
            require(
                abs(theta - Decimal.from_float(float.fromhex(p["temperature_sq_hex"])))
                < Decimal(2) ** -40,
                "temperature",
            )
        out, gap, worst = replay(p["branches"], p["mask"])
        check_rejection(p["branches"], out)
        runs = list(chain(bank["pilots"], bank["plain"], *bank["trials"].values()))
        require({r["mask"] for r in runs if r["arm"] == "dyadic"} == {out}, "frozen mask")
        require(out == d["mask"] == p["mask"] and not d["differing_signs"] and d["passed"], "fit")
        c = d["crest"]
        require(all(r["crest_limit"] == limit and r["crest_pass"] for r in runs), "claims")
        require(c["checks"] == groups * len({r["mask"] for r in runs}), "coverage")
        require(c["limit"] == limit and c["violations"] == 0, "crest")
        print(
            name,
            f"120 decisions, min gap {float(gap):.9g}, consistency {float(worst):.5g}, {c['checks']} crest checks",
        )


if __name__ == "__main__":
    main()
