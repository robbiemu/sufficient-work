"""Replay exact three-tile decisions or check the constructed normal W4A8 bank."""

from fractions import Fraction as Q
from itertools import zip_longest
from pathlib import Path
from runpy import run_path
import sys


def reply(label, budget, first_base, second_base, gains, prices, reverse=False):
    order = range(7, -1, -1) if reverse else range(8)
    best = None
    for mask in order:
        chosen = [i for i in range(3) if mask & (1 << i)]
        if second_base + sum(prices[i] for i in chosen) > budget:
            continue
        first = first_base - sum(gains[i] for i in chosen)
        if best is None or first < best[1]:
            best = (mask, first)
    fields = "infeasible" if best is None else f"{best[0]} {best[1]}"
    return f"{label} {budget} {fields}"


def construction():
    filename = (Path(__file__).resolve().parents[2] / "artifacts/tc-followup"
                / "normal-bits/construction.py")
    return run_path(str(filename))


def public_bank():
    # Rebuild all public arrays from the independent archived constructor.
    bank = construction()
    encode = bank["encode"]
    templates = []
    for i in range(76):
        for r, (copies, row) in enumerate(bank["weight_rows"](i)):
            s, left = encode(row, 7)
            t, right = encode(row, 8)
            yield f"R {i} {r} {copies} {s} {t}"
            for p, w in sorted(row.items()):
                if w:
                    yield f"W {i} {r} {p} {w} {left.get(p, 0)} {right.get(p, 0)}"
            if i == 0:
                templates.append(((s, left), (t, right)))

    peaks = {}
    for task in (0, 1):
        columns = bank["activation_columns"]([0] * 76, task, [0] * 4)
        for c, column in enumerate(columns):
            scale, codes = encode(column, 127)
            peak = max(map(abs, column.values()))
            peaks[scale] = peak
            yield f"C {task} {c} {scale} {peak}"
            for p, code in sorted(codes.items()):
                yield f"A {task} {c} {p} {code}"
            for r, pair in enumerate(templates):
                costs = [s * scale * sum(w * codes.get(p, 0) for p, w in weights.items())
                         for s, weights in pair]
                yield f"Q {task} {c} {r} {costs[0]} {costs[1]}"

    # Enumerate all admissible BF16 values, without using the endpoint formulas.
    positive = [m << shift for shift in range(1, 19) for m in range(128, 256)]
    for scale, peak in peaks.items():
        cells = {a: [] for a in range(-127, 128)}
        for x in [0, *positive, *(-v for v in positive)]:
            if abs(x) <= peak:
                cells[bank["nearest"](x, scale)].append(x)
        for a, values in cells.items():
            yield f"{scale} {a} {min(values)} {max(values)}"


def check_envelope():
    """A public A8 column can conceal an input outside the promised BF16 range."""
    bank = construction()
    column = bank["activation_columns"]([0] * 76, 0, [0] * 4)[0]
    unit, address = Q(1, 2**22), 584
    first = [column.get(i, 0) * unit for i in range(896)]
    if first[address] != Q(2)**-14:
        raise SystemExit("Unexpected starting entry in the archived column.")
    first[address] = 0
    second = first.copy()
    second[address] = Q(2) ** -133

    def half(word):
        exponent, mantissa = divmod(word, 1024)
        if not exponent:
            return mantissa * Q(2) ** -24
        return (1024 + mantissa) * Q(2) ** (exponent - 25)

    def fields(xs):
        target = max(map(abs, xs)) / 127
        word = min(range(1, 31744), key=lambda i: (abs(half(i) - target), i % 2))
        return word, tuple(max(-127, min(127, round(x / half(word)))) for x in xs)

    word, codes = fields(first)
    scale, public = bank["encode"](column, 127)
    if not (fields(second) == (word, codes) and word == 0x0F7F
            and half(word) == scale * unit
            and codes == tuple(public.get(i, 0) for i in range(896))
            and all(x == 0 or Q(2)**-14 <= abs(x) < 16 for x in first)
            and 0 < second[address] < Q(2)**-14):
        raise SystemExit("The subnormal example failed its A8 or magnitude checks.")

    change = Q(0)
    for copies, weights in bank["weight_rows"](0):
        def product(divisor):
            s, letters = bank["encode"](weights, divisor)
            return s * unit * half(word) * sum(v * codes[i] for i, v in letters.items())

        delta = product(7) - product(8)
        weight = weights.get(address, 0) * unit
        change += copies * 2 * delta * weight * (second[address] - first[address])
    if change != 31438977 * Q(2)**-195 or (change * 2**83).denominator != 2**112:
        raise SystemExit(f"Unexpected change in gain in the subnormal example: {change}")
    print("Matched the A8 column across the envelope boundary and the off-grid gain change.")


def compare_bank():
    n = 0
    for n, (expected, observed) in enumerate(zip_longest(public_bank(), sys.stdin), 1):
        if observed is None or observed.rstrip() != expected:
            raise SystemExit(f"Bank row {n}: expected {expected!r}, received {observed!r}")
    print(f"Matched {n} sparse bank, decoded-product and A8 endpoint records.")


def main():
    expected = [
        reply("report", b, 33, 0, (10, 12, 11), (8, 8, 9))
        for b in (-1, 8, 16, 17, 25)
    ]
    expected.extend(
        reply("tie", b, 100, 3, (5, 5, 5), (1, 1, 1), reverse=b == 5)
        for b in (3, 4, 5, 6)
    )
    expected.append(reply("boundary", 3, 4, 0, (2, 1, 1), (3, 1, 2)))
    expected.append(reply("reversed", 3, 4, 0, (2, 1, 1), (3, 1, 2), reverse=True))
    observed = sys.stdin.read().splitlines()
    if observed != expected:
        raise SystemExit(f"Expected {expected!r}\nReceived {observed!r}")
    print(f"Matched {len(expected)} three-tile priced replies.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--bank"]:
        compare_bank()
        check_envelope()
    elif len(sys.argv) == 1:
        main()
    else:
        raise SystemExit("usage: reference.py [--bank]")
