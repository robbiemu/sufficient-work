"""Production replay on two opposite ties and three exceptional panels."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys

from geometry import cover, dot

SPAN = Path(__file__).resolve().parents[2]/"span"
sys.path.insert(0, str(SPAN))
import paid_radius


def fixture():
    row = (3, -5, -5, -5)
    tables = [[(9,)*4]*15+[u, (0,)*4]+[(-9,)*4]*47
              for u in (row, tuple(-x for x in row))]
    early = (1 << 16)-1
    late = early+(1 << 15)
    pairs = cover(tables)
    assert pairs(F(1, 2), False) == {(late, early)}
    assert pairs(F(1, 2), True) == {(late, early), (early, early)}
    assert pairs(F(1), True) == {(late, early), (early, early), (early, late)}
    print("Opposing comparisons at radius 1/2 have one extra tied mask pair")


def main():
    fixture()
    data = json.loads((SPAN/"rays.json").read_bytes())
    for i in (1, 8, 11, 12, 14):
        old = json.loads((SPAN/f"regions/paid-{i:02}.json").read_bytes())
        fresh = json.loads(json.dumps(paid_radius.one(data[i])))
        for row in (old, fresh):
            for field in ("seconds", "used", "setup"):
                del row[field]
        assert old == fresh
        print("Reproduced nonclock fields", i, "distinct paid checks", old["extra_calls"])
        for name in (("span", "union") if i == 12 else ("union",)):
            w = old[name]["witness"]
            if i in (1, 8, 12):
                values = sorted((-dot(r, w["limit"]), k)
                                for k, r in enumerate(data[i]["tables"][int(i != 12)]))
                assert values[14][0] < values[15][0] == values[16][0] < values[17][0]
                print("Tie", i, name, values[15][1], values[16][1], "attained failure", w["hit"])


if __name__ == "__main__":
    assert __debug__
    main()
