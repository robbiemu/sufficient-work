"""A refresh must invalidate the cache even for an identical layer and group."""
import sys
import numpy as np
from products import Engine
from service import Service, undo


def check(library):
    engine = Engine(library, None)
    w = np.zeros((64,16), np.float32)
    prior = np.zeros_like(w)
    fresh = prior.copy()
    w[0,:2] = (8,1)
    fresh[32,1] = 127

    def ask(bank, cache, group):
        reader = Service("direct", engine, w, bank, cache, group, lambda: None)
        return undo(reader.ask(0), 1)

    # Deliberate misuse outside the harness. A label in this internal cache
    # designates immutable data, not a name that may point to a new bank.
    cache = {}
    assert ask(prior, cache, "x") == (0,0)
    assert ask(fresh, cache, "x") == (0,0)  # Stale. Wrong on the refresh.
    assert ask(fresh, cache, "fresh") == (1,0)
    assert ask(fresh, {}, "x") == (1,0)  # New job as in the trial.
    print("same stale key picks 0, a fresh bank requires 1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(sys.argv[1])
