"""Aggregate scale-interval decisions without searching over floating scales."""
from math import sqrt
from pathlib import Path
from statistics import median
from panels import TAGS, TASKS, load
from path import NAMES, GRID, BITS, CONTROLS

HERE = Path(__file__).resolve().parent


def totals(states):
    return [sum(int(flags[k]) for flags in states) for k in range(len(NAMES))]


def show(nums):
    return " ".join(f"{v:2d}" for v in nums)


def profile(items, window):
    # Every event in range is isolated and changes a label. At the event
    # itself the whole tuple is one of the two incident tuples.
    states = {t: r["controls"]["1/16"]["flags"] if window else r["initial"] for t, r in items.items()}
    events = []
    both = {t: set() for t in items}
    for t, r in items.items():
        for cell, after, tie, cause in r["events"]:
            i = int(cell)
            assert tie in ("L", "R")
            if window:
                assert not (i*257 <= GRID <= (i+1)*257 or i*257 <= 256*GRID <= (i+1)*257)
                if not GRID < i*257 < GRID*256:
                    continue
            events.append((i, t, after))
    assert len({i for i, t, a in events}) == len(events)
    counts = [totals(states.values())]
    for i, t, after in sorted(events):
        before = states[t]
        assert before != after
        both[t].update(k for k in range(len(NAMES)) if before[k] != after[k])
        states[t] = after
        counts.append(totals(states.values()))
    if window:
        assert states == {t: r["controls"]["16"]["flags"] for t, r in items.items()}
    low, high = [list(map(f, zip(*counts))) for f in (min, max)]
    moving = [sum(k in x for x in both.values()) for k in range(len(NAMES))]
    return low, high, moving


def report(rows, bal, subset, label):
    items = {t: rows[t[0]][t[1]] for t in subset}
    print(label, "requests", len(subset))
    for name in (*CONTROLS, "common", "layer"):
        values = [bal[task][tag][name] if name in ("common", "layer")
                  else rows[task][tag]["controls"][name] for task, tag in subset]
        print(f"  {name:>6}", show(totals([u["flags"] for u in values])),
              f"medians tau {median(1-u['m']/1008 for u in values):.5f}",
              f"centered {median(u['cos'] for u in values):.5f}")
    for win in (False, True):
        low, high, moving = profile(items, win)
        print(f"  {'window' if win else 'ray':>6}", show(low), "to", show(high), "changed", show(moving))
    print("  swaps", sum(r["swaps"] for r in items.values()), "opposite", sum(r["opposite_sign"] for r in items.values()),
          "set changes", sum(r["changes"] for r in items.values()), "labels", sum(len(r["events"]) for r in items.values()))


def main():
    assert __debug__
    path = load(HERE/"path.json")
    assert path["bits"] == BITS and tuple(path["metrics"]) == NAMES
    rows, bal = path["rows"], load(HERE/"balance.json")
    assert set(rows) == set(bal) == set(TASKS)
    print("Counts in order", *NAMES)
    for tag in (*TAGS, "both"):
        for model in ("70", "160", "both"):
            subset = [(t, q) for t in TASKS for q in TAGS if (tag in (q, "both") and model in (t.split("-")[0], "both"))]
            report(rows, bal, subset, tag+" "+model)
    for tag in TAGS:
        for route in ("common", "layer"):
            ratios = [x for t in TASKS for x in bal[t][tag][route]["r"]]
            print(tag, route, "min/median/max r", *(f"{v:.6f}" for v in (min(ratios), median(ratios), max(ratios))))
            for j, name in enumerate(NAMES):
                yes, always, attainable = set(), set(), set()
                for t in TASKS:
                    row = rows[t][tag]
                    flags = [row["initial"]]+[e[1] for e in row["events"]]
                    if bal[t][tag][route]["flags"][j] == "1":
                        yes.add(t)
                    if all(f[j] == "1" for f in flags):
                        always.add(t)
                    if any(f[j] == "1" for f in flags):
                        attainable.add(t)
                if route == "common":
                    assert always <= yes <= attainable
                print(f"  {name:>8}", "always", len(always), "possible", len(attainable),
                      "achieved outside ray", sorted(yes-attainable))
    for t in ("70-program3", "160-program1", "70-quartz1"):
        r = rows[t]["single"]
        print(t, "single initial", r["initial"])
        for cell, after, side, cause in r["events"]:
            a = int(cell)
            print(f"  r ~ {sqrt(a/(GRID-a)):12.7f}", after, "tie", side, cause)


if __name__ == "__main__":
    main()
