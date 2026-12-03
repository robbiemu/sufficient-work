"""An exact Eq. 4 header collision, plus a separate BF16 production-reader replay.

Keys are integer scalars. The exact calculation uses query log(2), so each
row weight is a rational power of two. The implementation run uses a distinct,
BF16-representable query and its independent dense enclosure.
"""

import argparse
from dataclasses import dataclass, fields
from fractions import Fraction as F
from itertools import combinations, permutations
import json
from pathlib import Path
import sys


PREFIX = 38
SUFFIX = 16
HEADS = 6
TARGET = F(1, 20)
CASES = {
    "interior": [-2, 2, -1, 1, -1, 1] + [0] * 26,
    "endpoints": [-2, 2, -2, 2, 0, 0] + [0] * 26,
}
SHORT = [-1, 1] * 3
# For q = log(2), this majorizes exp(q x) on the full permitted integer
# alphabet {-2,-1,0,1,2}. The proof is the five exact rational comparisons.
CUBIC = (F(1), F(11, 16), F(9, 32), F(1, 16))


@dataclass(frozen=True)
class Page:
    a: F
    z: F
    margin: F
    distortion: F

    @property
    def gain(self):
        return self.z - self.a


def coefficients(keys):
    # Because the displayed mean in both pages is zero, exp(mean score) = 1.
    assert sum(keys) == 0
    a = F(len(keys))
    power = F(2) ** max(abs(k) for k in keys)
    cosh = (power + 1 / power) / 2
    z = sum(F(2) ** k for k in keys)
    return Page(a, z, a * (cosh - 1), F(0))  # Every prompt value is zero.


def eq4(totals):
    z, m, d = totals
    return 2 * (m / (z + m) + d / z)


def update(totals, page):
    z, m, d = totals
    return z + page.gain, m - page.margin, d - page.distortion


def totals_from_partition(pages, opened):
    z = F(SUFFIX) + sum(p.z if i in opened else p.a for i, p in enumerate(pages))
    m = sum(p.margin for i, p in enumerate(pages) if i not in opened)
    d = sum(p.distortion for i, p in enumerate(pages) if i not in opened)
    return z, m, d


def feature_case(keys):
    for k in range(-2, 3):
        polynomial = sum(c * k ** j for j, c in enumerate(CUBIC))
        assert F(2) ** k <= polynomial
    pages = [coefficients(keys), coefficients(SHORT)]
    upper = []
    power_sums = []
    for page, rows in zip(pages, (keys, SHORT)):
        assert all(-2 <= k <= 2 and isinstance(k, int) for k in rows)
        moments = [sum(k ** j for k in rows) for j in range(len(CUBIC))]
        power_sums.append(moments)
        cap = min(page.margin, sum(c * m for c, m in zip(CUBIC, moments)) - page.a)
        assert page.gain <= cap <= page.margin
        upper.append(cap)
    z0 = totals_from_partition(pages, set())[0]
    m = min(p.margin for p in pages)
    d = min(p.distortion for p in pages)
    return {
        "integer_key_power_sums_0_to_3": power_sums,
        "feature_gain_caps": list(map(str, upper)),
        "margin_only_count_one_floor": str(eq4((z0 + max(p.margin for p in pages), m, d))),
        "feature_count_one_floor": str(eq4((z0 + max(upper), m, d))),
    }


def ideal_case(keys):
    pages = [coefficients(keys), coefficients(SHORT)]
    initial = totals_from_partition(pages, set())
    exact_output = F(SUFFIX) / (SUFFIX + sum(p.z for p in pages))
    subsets = {}
    floors = []
    for count in range(len(pages) + 1):
        gain = sum(sorted((p.gain for p in pages), reverse=True)[:count])
        m = sum(sorted(p.margin for p in pages)[:len(pages) - count])
        d = sum(sorted(p.distortion for p in pages)[:len(pages) - count])
        floor = eq4((initial[0] + gain, m, d))
        bounds = []
        for subset in combinations(range(len(pages)), count):
            expected = totals_from_partition(pages, subset)
            for order in permutations(subset):
                totals = initial
                for i in order:
                    totals = update(totals, pages[i])
                assert totals == expected
            bound = eq4(expected)
            error = abs(F(SUFFIX) / expected[0] - exact_output)
            assert error <= bound and floor <= bound
            bounds.append(bound)
            subsets[str(subset)] = {
                "Z_M_D": list(map(str, expected)),
                "bound": str(bound),
                "true_error": str(error),
                "accepts": bound <= TARGET,
            }
        # On these particular rows, a common choice attains all three optima.
        assert floor == min(bounds)
        floors.append(str(floor))
    feature = feature_case(keys)
    assert F(feature["margin_only_count_one_floor"]) <= F(feature["feature_count_one_floor"]) <= F(floors[1])
    return {
        "full_page_a_z_gain_m_d": list(map(str, (
            pages[0].a, pages[0].z, pages[0].gain, pages[0].margin, pages[0].distortion))),
        "short_page_a_z_gain_m_d": list(map(str, (
            pages[1].a, pages[1].z, pages[1].gain, pages[1].margin, pages[1].distortion))),
        "floors_by_count": floors, "dense_output": str(exact_output), "subsets": subsets,
        "scalar_feature_floor": feature,
    }


def finite_cases(scripts):
    sys.path.insert(0, str(scripts.resolve()))
    import numpy as np
    from kv_cert_reference import dense_reference_bounds
    from kv_refinekv_rescore import Group, Header

    # Nearest BF16 value to log(2). All K/V and six queries are exact BF16.
    q = np.full((HEADS, 1), 177 / 256, dtype=np.float64)
    v = np.asarray([0] * PREFIX + [1] * SUFFIX, dtype=np.float64)[:, None]
    cases, headers = {}, []
    for name, full in CASES.items():
        k = np.asarray(full + SHORT + [0] * SUFFIX, dtype=np.float64)[:, None]
        header = Header.build(k, v, PREFIX)
        headers.append(header)
        reference = dense_reference_bounds(q, k, v)
        group = Group(header, q, k, v, PREFIX, reference=reference)
        result, output = group.run("fixed")
        assert len(result["issued_per_head"]) == HEADS
        assert group.directed_candidates > 0 and max(result["issued_per_head"]) <= float(TARGET)
        cases[name] = {
            "opened_prompt_rows": result["opened_prompt_rows"],
            "issued_per_head": result["issued_per_head"], "output": output[:, 0].tolist(),
            "directed_candidates_checked": group.directed_candidates,
            "budget_test_after_opening_first_page": result["prefix_checks"]["8"],
        }
    equal_fields = []
    for item in fields(headers[0]):
        left = getattr(headers[0], item.name)
        right = getattr(headers[1], item.name)
        assert left.dtype == right.dtype and left.shape == right.shape
        assert left.tobytes() == right.tobytes(), item.name
        equal_fields.append(item.name)
    assert cases["interior"]["opened_prompt_rows"] == 38
    assert cases["endpoints"]["opened_prompt_rows"] == 32
    return {
        "query": "177/256", "heads": HEADS, "numpy": np.__version__,
        "equal_stored_header_fields": equal_fields, "cases": cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scripts", type=Path, required=True,
                        help="directory containing the pinned kv_refinekv_rescore.py")
    args = parser.parse_args()
    ideal = {name: ideal_case(keys) for name, keys in CASES.items()}
    assert ideal["interior"]["floors_by_count"][1] == "12/235"
    assert ideal["endpoints"]["floors_by_count"][1] == "1/20"
    assert not ideal["interior"]["subsets"]["(0,)"]["accepts"]
    assert ideal["endpoints"]["subsets"]["(0,)"]["accepts"]
    assert ideal["interior"]["scalar_feature_floor"]["feature_count_one_floor"] == "8/157"
    assert ideal["endpoints"]["scalar_feature_floor"]["feature_count_one_floor"] == "1/20"
    result = {
        "exact_real_query": "log(2)", "exact": ideal,
        "finite_reader": finite_cases(args.scripts),
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
