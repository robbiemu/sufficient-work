"""Generate once in an empty location, archive before computing any gradients."""
import json
from pathlib import Path
from random import SystemRandom
import sys


def new_draws():
    source = SystemRandom()
    return {
        f"{corpus}{index}-{loss}-{query}":
            {**{policy: source.sample(range(64), 64)
                for policy in ("kendall", "recall", "exact", "thinned")},
             "coin": source.randrange(40)}
        for corpus in ("easy", "challenge", "openbook", "hellaswag", "dev")
        for index in range(2 if corpus == "dev" else 8)
        for loss in ("letter", "text") for query in ("single", "average")
    }


if __name__ == "__main__":
    with Path(sys.argv[1]).open("x") as f:
        json.dump(new_draws(), f, separators=(",", ":"), sort_keys=True)
        f.write("\n")
