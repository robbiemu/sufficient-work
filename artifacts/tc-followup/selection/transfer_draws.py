"""Run once before transfer. Always replay the saved result."""
import json
from pathlib import Path
from random import SystemRandom
import sys

if __name__ == "__main__":
    rng = SystemRandom()
    rows = {}
    for kind in ("common", "quartz", "wiki", "program", "dev"):
        for i in range(1 if kind == "dev" else 4):
            for q in ("single", "average"):
                rows[f"{kind}{i}-{q}"] = {**{p: rng.sample(range(64), 64)
                    for p in ("kendall", "recall", "exact", "thinned")}, "coin": rng.randrange(40)}
    with Path(sys.argv[1]).open("x") as f:
        json.dump(rows, f, sort_keys=True, separators=(",", ":"))
        f.write("\n")
