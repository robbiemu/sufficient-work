"""Small integration check using the public row request function after check.py."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path("shared").resolve()))
from row_query import request


def probe(r, budget, expected):
    i, u = r["pos"], F(r["tick"])
    got = request(i, budget)
    physical = u*F(r["second_budget"]) if budget == "middle" else F(budget)
    assert F(got["max_second"]) == physical and got["status"] == expected
    if expected == "optimal":
        assert F(got["first_error"]) == r["first"]*u
        assert F(got["second_error"]) == r["valid_from"]*u <= physical
        if got["certificate"].endswith(".json"):
            src = Path("shared/midpoints") / f"midpoint-{i:03d}.json"
            assert got["certificate"] == src.name
            assert got["modes"][0]["mask_hex"] == json.loads(src.read_text())["proof"]["candidate"]
            assert F(got["certified_before"]) == r["before"]*u
            assert F(got["certified_from"]) == r["valid_from"]*u
    if expected == "unresolved":
        assert F(got["lower_first"]) <= F(got["feasible_first"])
        assert "first_error" not in got and "certified_before" not in got


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    rows = json.loads(Path("reports/midpoint.json").read_text())["rows"]
    for i in (0, 37, 158, 165):
        r = rows[i]
        lo, hi, u = r["valid_from"], r["before"], F(r["tick"])
        probe(r, "middle", "optimal")
        probe(r, str(lo*u), "optimal")
        probe(r, str((lo-F(1, 2))*u), "infeasible" if i == 0 else "unresolved")
        if hi is not None:
            probe(r, str((hi-F(1, 2))*u), "optimal")
            probe(r, str(hi*u), "unresolved")
        print(i, "boundary probes passed")
    probe(rows[158], "966.737712", "unresolved")
    probe(rows[165], "1121.511725", "unresolved")
    print("both rounded requests unresolved")
