#!/usr/bin/env python3
"""Search exact rounding-cell feasibility for coupled ternary 2-by-2 products.

The target matrices are rational, and the nonlinear arithmetic formulation is
over the reals. Failure to finish an SMT query is recorded separately.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import product
import json
from time import perf_counter

import z3


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def determinant(matrix):
    a, b, c, d = matrix
    return a * d - b * c


def adjugate(matrix):
    a, b, c, d = matrix
    return (d, -b, -c, a)


def quotient(matrix, scalar):
    return tuple(Fraction(z, scalar) for z in matrix)


def nearest_codes(matrix):
    return tuple(int(x > Fraction(1, 2)) - int(x < -Fraction(1, 2)) for x in matrix)


def canonical_factor_pair(left, right):
    # Independent signs and the order of the two contracted directions preserve all products.
    channels = []
    for k in (0, 1):
        terms = (left[k], left[2 + k], right[2 * k], right[2 * k + 1])
        channels.append(max(terms, tuple(-u for u in terms)))
    first, second = sorted(channels)
    return (first[0], second[0], first[1], second[1]), (*first[2:], *second[2:])


def code_alphabet():
    matrices = list(product((-1, 0, 1), repeat=4))
    alphabet = defaultdict(set)
    for left in matrices:
        for right in matrices:
            alphabet[multiply(left, right)].add(canonical_factor_pair(left, right))
    return {key: sorted(vals) for key, vals in alphabet.items()}


def cells(quantities, scale, codes):
    out = []
    for value, code in zip(quantities, codes, strict=True):
        if code == 1:
            out.append(2 * value > scale)
        elif code == -1:
            out.append(2 * value < -scale)
        else:
            out.extend((-scale <= 2 * value, 2 * value <= scale))
    return out


def center_factorization(target, left, right):
    if (dl := determinant(left)):
        y = quotient(multiply(adjugate(left), target), dl)
        if nearest_codes(y) == right:
            return left, y
    if (dr := determinant(right)):
        x = quotient(multiply(target, adjugate(right)), dr)
        if nearest_codes(x) == left:
            return x, right
    return None


def checked_factorization(target, out, a, b):
    assert multiply(a, b) == target
    assert multiply(nearest_codes(a), nearest_codes(b)) == out
    return ([str(x) for x in a], [str(y) for y in b])


def match_effective_cell(target, pair, timeout):
    left, right = pair
    x = z3.Reals("x_11 x_12 x_21 x_22")
    delta = determinant(x)
    target_z3 = tuple(z3.RealVal(f"{v.numerator}/{v.denominator}") for v in target)
    a = multiply(adjugate(x), target_z3)
    solver = z3.SolverFor("QF_NRA")
    solver.set(timeout=timeout)
    solver.add(*cells(x, 1, left))
    solver.add(z3.Or(z3.And(delta > 0, *cells(a, delta, right)),
                     z3.And(delta < 0, *cells(tuple(-u for u in a), -delta, right))))
    certificate = solver.check()
    if certificate != z3.sat:
        return str(certificate), None
    model = [solver.model().eval(coord, model_completion=True) for coord in x]
    if not all(z3.is_rational_value(v) for v in model):
        return "sat-algebraic", [str(v) for v in model]
    exact_x = tuple(Fraction(v.numerator_as_long(), v.denominator_as_long()) for v in model)
    exact_y = quotient(multiply(adjugate(exact_x), target), determinant(exact_x))
    return "sat", (exact_x, exact_y)


def search_case(target, alphabet, timeout, max_groups):
    def squared_error(code):
        return sum((x - y) ** 2 for x, y in zip(target, code, strict=True))

    by_loss = defaultdict(list)
    for code in alphabet:
        by_loss[squared_error(code)].append(code)
    lost = []
    calls = 0
    skippable = sorted(by_loss)[:max_groups]
    for value in skippable:
        closest = sorted(by_loss[value])
        for out in closest:
            for left, right in alphabet[out]:
                if witness := center_factorization(target, left, right):
                    return lost, value, out, checked_factorization(target, out, *witness), calls, "sat"
        has_unknown = False
        count = 0
        for out in closest:
            for pair in alphabet[out]:
                verdict, witness = match_effective_cell(target, pair, timeout)
                calls += 1
                if verdict == "sat":
                    return lost, value, out, checked_factorization(target, out, *witness), calls, "sat"
                if verdict == "sat-algebraic":
                    return lost, value, out, witness, calls, verdict
                if verdict == "unknown":
                    has_unknown = True
                else:
                    count += 1
        if has_unknown:
            return lost, value, None, None, calls, "unknown"
        lost.append({"loss": str(value), "unreachable_outputs": len(closest),
                     "unsat_factor_orbits": count})
    return lost, None, None, None, calls, "max_groups"


def standard_targets(denominator):
    maximum = 2 * denominator
    for a in range(1, maximum + 1):
        for b in range(a + 1):
            for c in range(b + 1):
                for d in range(-a, a + 1):
                    numbers = (a, b, c, d)
                    if determinant(numbers):
                        yield tuple(Fraction(z, denominator) for z in numbers)


def named_targets():
    for m in (Fraction(3), Fraction(17, 4), Fraction(19, 4), Fraction(5), Fraction(8), Fraction(32)):
        yield (m, Fraction(2), Fraction(2), m)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--denominator", type=int, default=4)
    parser.add_argument("--timeout", type=int, default=1200, help="Milliseconds per solver query")
    parser.add_argument("--max-groups", type=int, default=4)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--stride", type=int, default=1)
    parser.add_argument("--seconds", type=float, default=180)
    parser.add_argument("--named", action="store_true")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    if min(args.denominator, args.timeout, args.max_groups, args.stride) < 1:
        parser.error("Expected positive search settings")
    alphabet = code_alphabet()
    tally = defaultdict(int)
    start = perf_counter()
    anomalies = []
    cases = named_targets() if args.named else standard_targets(args.denominator)
    for idx, target in enumerate(cases):
        if perf_counter() - start > args.seconds:
            tally["wall_budget_exhausted"] = 1
            break
        if idx % args.stride:
            continue
        lost, value, out, witness, calls, status = search_case(target, alphabet, args.timeout, args.max_groups)
        tally[status] += 1
        tally["smt_queries"] += calls
        if lost or status != "sat" or args.named:
            row = {"target": list(map(str, target)), "unattainable_levels": lost,
                   "first_reached_loss": str(value) if status in ("sat", "sat-algebraic") else None,
                   "unresolved_loss": str(value) if status == "unknown" else None,
                   "code_product": out, "witness": witness,
                   "solver_queries": calls, "status": status}
            print(json.dumps(row), flush=True)
            anomalies.append(row)
        if args.limit is not None and sum(tally[a] for a in ("sat", "sat-algebraic", "unknown", "max_groups")) >= args.limit:
            break
    summary = {"code_outputs": len(alphabet), "factor_orbits": sum(map(len, alphabet.values())),
               "solver_version": z3.get_version_string(), "parameters": vars(args),
               "tally": dict(tally), "seconds": perf_counter() - start, "selected_cases": anomalies}
    with open(args.output, "w", encoding="utf-8") as stream:
        json.dump(summary, stream, indent=2)
        stream.write("\n")
    print(json.dumps(summary["tally"]), flush=True)


if __name__ == "__main__":
    main()
