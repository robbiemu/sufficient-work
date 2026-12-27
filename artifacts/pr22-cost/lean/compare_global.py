"""Compare the formal executable's shared fixtures with the measured Python control."""
from hashlib import sha256
import json
from pathlib import Path
import sys
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import decisions


def require(got, expected, label):
    if got != expected:
        raise ValueError(f"{label}: got {got!r}, expected {expected!r}")


def exhaustive(table, budget):
    best = None
    for mask in range(1 << len(table)):
        chosen = [row[(mask >> i) & 1] for i, row in enumerate(table)]
        price = sum(a for a, _ in chosen)
        cost = sum(b for _, b in chosen)
        candidate = price, mask
        if cost <= budget and (best is None or candidate < best):
            best = candidate
    return "infeasible" if best is None else {"mask": best[1], "price": best[0]}


def compare(case):
    name = case["name"]
    rows = [[((a, e), (b, f)) for a, e, b, f in row] for row in case["rows"]]
    actual = case["actual"]
    require(len(actual), len(rows), f"{name} truth rows")
    for row, truth in zip(rows, actual):
        require((len(row), len(truth)), (2, 2), f"{name} binary choices")
        for ((a, e), (b, f)), (price, cost) in zip(row, truth):
            require(abs(a - price) <= e and abs(b - cost) <= f, True, name)
    meter = {"expanded": 0}
    with patch.multiple(decisions, WORK=case["work"], MEMORY=case["memory"]):
        plan = decisions.global_plan(rows, meter=meter)
        reply = decisions.global_gate(plan, case["budget"])
    if plan is None:
        require(case["states"], None, f"{name} capacity")
    else:
        width, ea, eb, states = plan
        require(width, len(rows), f"{name} packed width")
        require([ea, eb], case["radius"], f"{name} uniform radii")
        require([list(s) for s in states], case["states"], f"{name} sorted states")
        require(meter["expanded"], case["expanded"], f"{name} expanded pairs")
    if case["localAbstain"]:
        local = decisions.mask_gate(decisions.mask_plan(rows), case["budget"])
        require(local is decisions.WAIT, True, f"{name} tilewise decision")
    if reply is decisions.WAIT:
        expected = "wait"
        priced = "wait"
    else:
        expected = "infeasible" if reply is None else {"mask": reply[0], "price": reply[1]}
        priced = exhaustive(actual, case["budget"])
        exact_mask = priced if priced == "infeasible" else {"mask": priced["mask"], "price": None}
        require(expected, exact_mask, f"{name} all-mask comparison")
    require(case["reply"], expected, f"{name} mask reply")
    require(case["priced"], priced, f"{name} exact price")


def main():
    records = Path(sys.argv[1]).read_text().splitlines()
    if not records:
        raise ValueError("empty global replay transcript")
    for line in records:
        compare(json.loads(line))
    digest = sha256(Path(decisions.__file__).read_bytes()).hexdigest()
    print(f"Python {sys.version.split()[0]} checked {len(records)} shared global fixtures")
    print(f"decisions.py SHA-256 {digest}")


if __name__ == "__main__":
    main()
