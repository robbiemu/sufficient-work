"""Compare the Lean replay with a butterfly transform and Python's exact Fraction rounding."""

from argparse import ArgumentParser
from difflib import unified_diff
from fractions import Fraction
from math import isqrt
import sys


def raw_walsh(row, signs):
    assert len(row) == len(signs)
    values = [Fraction(x * s) for x, s in zip(row, signs)]
    width = len(values)
    assert width > 0 and width & (width - 1) == 0
    half = 1
    while half < width:
        for start in range(0, width, 2 * half):
            for j in range(start, start + half):
                left, right = values[j], values[j + half]
                values[j], values[j + half] = left + right, left - right
        half *= 2
    return values


def normalized(row, signs):
    width_root = isqrt(len(row))
    assert width_root**2 == len(row)
    return [x / width_root for x in raw_walsh(row, signs)]


def code(x):
    return min(7, max(-7, round(x)))


def quantize(row, clip):
    step = clip * max(map(abs, row)) / 7
    if step == 0:
        return step, sum(x**2 for x in row)
    return step, sum((step * code(x / step) - x) ** 2 for x in row)


def within(row, signs, threshold):
    bound = threshold * sum(x**2 for x in row)
    return str(all(w**2 <= bound for w in raw_walsh(row, signs))).lower()


def show(values):
    return ",".join(map(str, values))


def expected_lines():
    plain, flip = [1, 1, 1, 1], [1, 1, 1, -1]
    ones, witness = [1, 1, 1, 1], [1, 1, 1, 4]
    fixed_clip = Fraction(9, 10)
    rows = [("plain", plain), ("flip-last", flip)]
    for label, signs in rows:
        yield f"ones/{label} {show(normalized(ones, signs))}"
    for label, signs in rows:
        y = normalized(witness, signs)
        abs_step, abs_error = quantize(y, Fraction(1))
        clip_step, clip_error = quantize(y, fixed_clip)
        yield (f"int4/{label} {show(y)} peak={max(map(abs, y))} "
               f"absmax-step={abs_step} absmax-SSE={abs_error} "
               f"clip-step={clip_step} clip-SSE={clip_error}")
    yield (f"certificate T=4 {within(ones, plain, 4)} "
           f"T=15/4 {within(ones, plain, Fraction(15, 4))}")
    yield f"width-one {show(normalized([3], [-1]))}"
    zeros = [0] * 4
    yield f"zero-row T=0 {within(zeros, plain, 0)} clip-SSE={quantize(zeros, fixed_clip)[1]}"
    ties = [Fraction(i, 2) for i in (-5, -3, -1, 1, 3, 5)]
    yield f"half-integer codes {show(map(code, ties))}"
    # Each length-two child of the normalized all-ones row has spectrum (1,0).
    # At temperature 2 log 2 its two moments are cosh(2 log 2)=17/8 and 1.
    high, low = Fraction(17, 8), Fraction(1)
    shift = int(2 * high * low < high**2 + low**2)
    mask = [1, 1, 1, (-1)**shift]
    values = normalized(ones, mask)
    mean = sum((Fraction(2)**(2*v) + Fraction(2)**(-2*v))/2
               for v in map(int, values)) / 4
    def work(m, k):
        width = 2**k
        merge_work = 0
        for level in range(k):
            h = 2**level
            per_merge = 2*m + 14*m*h + 18*m*(h-1) + level
            merge_work += width//(2*h)*per_merge
        return merge_work + 7*m*width + 2*m + 1
    yield f"selector/four mask={show(mask)} output={show(values)} mean={mean} work={work(1,2)}"
    yield f"selector/zero-width-one mask=1 output=0 mean=1 work={work(1,0)}"


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare the Lean output on stdin")
    args = parser.parse_args()
    expected = list(expected_lines())
    if args.check:
        actual = sys.stdin.read().splitlines()
        if actual != expected:
            print("\n".join(unified_diff(expected, actual, "Python", "Lean", lineterm="")),
                  file=sys.stderr)
            sys.exit(1)
        print(f"All {len(expected)} Lean output lines agree with the independent Fraction replay.")
    else:
        print("\n".join(expected))
