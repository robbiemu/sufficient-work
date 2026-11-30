#!/usr/bin/env python3
"""Audit partial softmax cutoff rules using exact integer score comparisons."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import csv
import io
import zipfile


ARCHIVE_SHA256 = "0d7b054fea010270e9b3f06411c654c5e59547732ad626381980baffe0a23fb0"
CLASSES = range(10)
CUTOFFS = ((0, 1), (1, 256), (1, 64), (1, 16))
PREFIXES = (1, 2, 4)


def load_data(archive, member):
    with archive.open(member) as infile:
        rows = csv.reader(io.TextIOWrapper(infile, encoding="ascii"))
        data = []
        for row in rows:
            values = list(map(int, row))
            bits = sum((pixel >= 8) << pos for pos, pixel in enumerate(values[:-1]))
            data.append((bits, values[-1]))
        return data


def fit_prototypes(data):
    counts = [[0] * 64 for _ in CLASSES]
    sizes = [0] * 10
    for bits, label in data:
        sizes[label] += 1
        for pos in range(64):
            counts[label][pos] += bits >> pos & 1
    return [sum((2 * count >= size) << pos for pos, count in enumerate(row))
            for size, row in zip(sizes, counts)]


def head_exponentials(bits, prototypes):
    # All true softmax exponentials are multiplied by the same 2**64.
    return [1 << (64 - (bits ^ center).bit_count()) for center in prototypes]


def exact_gradient_check(bits_i, label_i, raw_i, bits_v, label_v, raw_v):
    z_i, z_v = sum(raw_i), sum(raw_v)
    value = 0
    for j in CLASSES:
        for pos in range(65):
            activation_i = 1 if pos == 64 else ((bits_i >> pos) & 1)
            activation_v = 1 if pos == 64 else ((bits_v >> pos) & 1)
            grad_i_numerator = activation_i * (raw_i[j] - (j == label_i) * z_i)
            grad_v_numerator = activation_v * (raw_v[j] - (j == label_v) * z_v)
            value += grad_i_numerator * grad_v_numerator
    return value


def raw_decision(partial, low_coeff, high_coeff):
    if low_coeff >= 0 and (partial > 0 or (partial == 0 and high_coeff > 0)):
        return True
    if high_coeff <= 0 and partial <= 0:
        return False
    return None


def count_decision(counts, decision, actual, computed_rows):
    counts[0] += decision is True
    counts[1] += decision is False
    counts[2] += decision is None
    counts[3] += computed_rows
    counts[4] += actual
    assert decision is None or decision == actual


def read_digits(archive_path):
    archive_bytes = archive_path.read_bytes()
    assert sha256(archive_bytes).hexdigest() == ARCHIVE_SHA256
    with zipfile.ZipFile(io.BytesIO(archive_bytes)) as archive:
        train = load_data(archive, "optdigits.tra")
        test = load_data(archive, "optdigits.tes")
    return train, test


def check_digits(train, test, probes):
    prototypes = fit_prototypes(train)
    exact_train = [(bits, y, raw, sum(raw)) for bits, y in train
                   for raw in [head_exponentials(bits, prototypes)]]
    exact_test = [head_exponentials(bits, prototypes) for bits, _ in test]
    accuracy = sum(max(CLASSES, key=raw.__getitem__) == y
                   for (_, y), raw in zip(test, exact_test))
    print(f"classifier accuracy {accuracy}/{len(test)}")
    results = defaultdict(lambda: [0, 0, 0, 0, 0])
    for index, ((bits_v, y_v), raw_v) in enumerate(zip(test[:probes], exact_test)):
        z_v = sum(raw_v)
        query = raw_v.copy()
        query[y_v] -= z_v
        order = [y_v] + sorted((j for j in CLASSES if j != y_v),
                               key=lambda j: (-raw_v[j], j))
        global_min, global_max = min(query), max(query)
        prefixes = []
        for k in PREFIXES:
            tail = [query[j] for j in order[k:]]
            prefixes.append((k, order[:k], min(tail), max(tail)))
        for row, (bits_i, y_i, raw_i, z_i) in enumerate(exact_train):
            h_num = (bits_i & bits_v).bit_count() + 1
            full_dot = sum(r * v for r, v in zip(raw_i, query))
            full_numerator = h_num * (full_dot - z_i * query[y_i])
            denominator = 64 * z_i * z_v
            if row == index:
                assert full_numerator == exact_gradient_check(
                    bits_i, y_i, raw_i, bits_v, y_v, raw_v)
            for k, known, low_value, high_value in prefixes:
                mass = sum(raw_i[j] for j in known)
                observed = sum(raw_i[j] * query[j] for j in known)
                for num, den in CUTOFFS:
                    actual = den * full_numerator > num * denominator
                    shift = h_num * den * query[y_i] + 64 * num * z_v
                    partial = h_num * den * observed - shift * mass
                    low = h_num * den * low_value - shift
                    high = h_num * den * high_value - shift
                    cold = raw_decision(partial, low, high)
                    lower = partial + (z_i - mass) * low
                    upper = partial + (z_i - mass) * high
                    warm = None
                    if lower > 0 or (lower == 0 and high > low and z_i > mass):
                        warm = True
                    elif upper <= 0:
                        warm = False
                    for name, decision in (("raw_logits", cold), ("known_Z", warm)):
                        computed_rows = 10 if decision is None else k
                        count_decision(results[name, k, num, den], decision, actual, computed_rows)
                    # Initial all-coefficient bound can settle some cases before a K-row query.
                    global_low = h_num * den * global_min - shift
                    global_high = h_num * den * global_max - shift
                    initial = raw_decision(0, global_low, global_high)
                    for name, decision in (("raw_with_initial", cold), ("Z_with_initial", warm)):
                        staged = decision if initial is None else initial
                        computed_rows = (10 if decision is None else k) if initial is None else 0
                        count_decision(results[name, k, num, den], staged, actual, computed_rows)
    size = len(train) * len(test[:probes])
    print(f"pair count {size}, all-class evaluations per query sweep {10 * size}")
    print("mode k threshold certified_true certified_false fallback class_reads full_true")
    for (mode, k, num, den), counts in sorted(results.items()):
        assert sum(counts[:3]) == size
        print(mode, k, f"{num}/{den}", *counts)


def exact_examples():
    u = [Fraction(-1, 2), Fraction(1, 4), Fraction(1, 8), Fraction(1, 16),
         Fraction(1, 32), Fraction(1, 32)]
    for numerators in [(8, 1, 4, 1, 1, 1), (1, 8, 4, 1, 1, 1),
                       (1, 1, 11, 1, 1, 1), (1, 1, 1, 1, 11, 1)]:
        p = [Fraction(n, 16) for n in numerators]
        z = sum(a * b for a, b in zip(p[:2], u[:2])) - u[3]
        m = 1 - sum(p[:2])
        lower, upper = z + m * min(u[2:]), z + m * max(u[2:])
        score = sum(a * b for a, b in zip(p, u)) - u[3]
        assert lower <= score <= upper
        print("known_Z witness", numerators, str(lower), str(upper), str(score))
    for label, exponentials in [(0, [1] * 6), (3, [1] * 6),
                                (3, [1, 12] + [Fraction(1, 16)] * 4),
                                (3, [1, 12] + [1] * 4)]:
        weights = [value - u[label] - Fraction(1, 8) for value in u]
        partial = sum(x * w for x, w in zip(exponentials[:2], weights[:2]))
        decision = raw_decision(partial, min(weights[2:]), max(weights[2:]))
        full = sum(x * w for x, w in zip(exponentials, weights))
        assert decision is None or decision == (full > 0)
        print("raw witness", label + 1, str(partial), str(full), decision)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path, nargs="?", help="pinned UCI optdigits.zip")
    parser.add_argument("probes", type=int, nargs="?", default=100)
    parser.add_argument("--native-input", action="store_true", help="emit the native timing input")
    args = parser.parse_args()
    if args.probes < 1:
        parser.error("probes must be positive")
    if args.native_input:
        if not args.dataset:
            parser.error("--native-input requires the dataset")
        train, test = read_digits(args.dataset)
        probes = test[:args.probes]
        print(len(train), len(probes))
        for prototype in fit_prototypes(train):
            print(f"{prototype:x}")
        for mask, label in train + probes:
            print(f"{mask:x} {label}")
        return

    exact_examples()
    if args.dataset:
        train, test = read_digits(args.dataset)
        check_digits(train, test, args.probes)


if __name__ == "__main__":
    main()
