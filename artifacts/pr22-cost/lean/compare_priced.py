"""Compare the priced Lean fixtures with both Python searches and all original masks."""
from hashlib import sha256
import json
from pathlib import Path
import sys
from unittest.mock import patch

from compare_global import decisions, exhaustive, require


def wire(reply):
    if reply is decisions.WAIT:
        return "wait"
    if reply is None:
        return "infeasible"
    return {"mask": reply[0], "price": reply[1]}


def all_mask_curve(table, ceiling=None):
    points = []
    for mask in range(1 << len(table)):
        chosen = [row[(mask >> i) & 1] for i, row in enumerate(table)]
        cost = sum(cost for _, cost in chosen)
        if ceiling is None or cost <= ceiling:
            points.append((cost, sum(price for price, _ in chosen), mask))
    curve = []
    for budget in sorted({cost for cost, _, _ in points}):
        best = min((p, mask) for cost, p, mask in points if cost <= budget)
        if not curve or best != curve[-1][1:]:
            curve.append((budget, *best))
    return curve


def attempt(build, *args, **kwargs):
    try:
        return build(*args, **kwargs)
    except decisions.frontier.ResourceLimit:
        return decisions.WAIT


def compare(case):
    name, budget, ceiling = case["name"], case["budget"], case["ceiling"]
    actual = case["actual"]
    rows = [[((a, 0), (b, f)) for a, b, f in row] for row in case["rows"]]
    require(len(rows), len(actual), f"{name} truth rows")
    lower, upper = [], []
    for row, truth in zip(rows, actual):
        require((len(row), len(truth)), (2, 2), f"{name} binary choices")
        lower.append([])
        upper.append([])
        for ((price, _), (center, radius)), (a, b) in zip(row, truth):
            require(a == price and abs(b - center) <= radius, True, f"{name} valid cells")
            lower[-1].append((price, max(0, center - radius)))
            upper[-1].append(center + radius)

    meter = {"expanded": case["spent"]}
    exact_meter = meter.copy()
    with patch.multiple(decisions, WORK=case["work"], MEMORY=case["memory"]):
        plan = attempt(decisions.price_plan, rows, meter=meter)
        if plan is decisions.WAIT:
            require((case["quotes"], case["quoteExpanded"]), (None, None), f"{name} price cap")
            gate = fallback = decisions.WAIT
        else:
            expected_quotes = [
                (cost, price, mask, sum(row[(mask >> i) & 1] for i, row in enumerate(upper)))
                for cost, price, mask in all_mask_curve(lower)
            ]
            require(plan, expected_quotes, f"{name} all optimistic breakpoints and upper sums")
            require(case["quotes"], [list(q) for q in plan], f"{name} Lean quotes")
            require(case["quoteExpanded"], meter["expanded"], f"{name} priced expansion count")
            gate = decisions.price_gate(plan, budget)
            fallback = gate
            if gate is decisions.WAIT:
                rebuilt = attempt(decisions.exact_curve, actual, meter=meter)
                if rebuilt is not decisions.WAIT:
                    require(rebuilt, all_mask_curve(actual), f"{name} rebuilt exact breakpoints")
                    fallback = decisions.exact_reply(rebuilt, budget)
        curve = attempt(decisions.exact_curve, actual, ceiling=ceiling, meter=exact_meter)
        if curve is decisions.WAIT:
            require((case["exactStates"], case["exactExpanded"]), (None, None), f"{name} exact cap")
            exact_reply = decisions.WAIT
        else:
            require(curve, all_mask_curve(actual, ceiling), f"{name} all exact breakpoints")
            require(case["exactStates"], [list(s) for s in curve], f"{name} Lean exact states")
            require(case["exactExpanded"], exact_meter["expanded"], f"{name} exact expansion count")
            exact_reply = decisions.exact_reply(curve, budget)

    truth = exhaustive(actual, budget)
    for field, answer in (("gate", gate), ("exactReply", exact_reply), ("fallback", fallback)):
        require(case[field], wire(answer), f"{name} {field}")
        if answer is not decisions.WAIT:
            require(case[field], truth, f"{name} {field} vs original masks")


def main():
    if sys.version_info < (3, 10):
        raise SystemExit("The priced Python replay needs Python 3.10 or newer for bisect_right(key=...).")
    with Path(sys.argv[1]).open() as stream:
        cases = [json.loads(line) for line in stream]
    if not cases:
        raise ValueError("empty priced replay transcript")
    for case in cases:
        compare(case)
    print(f"Python {sys.version.split()[0]} checked {len(cases)} shared priced fixtures")
    for module in (decisions, decisions.frontier):
        path = Path(module.__file__)
        print(f"{path.name} SHA-256 {sha256(path.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()
