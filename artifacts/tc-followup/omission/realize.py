"""Certify both Gram blocks for each actual proposal by exact congruence."""
from sweep import (Panel, TAGS, TASKS, REPORT, load, masks, combine, order)
from positive import positive


def main():
    report = load(REPORT)
    checks = full = 0
    for task in TASKS:
        panel = Panel(task, report)
        seen = set()
        for tag in TAGS:
            for name, depth, part, old in masks(panel, tag):
                if part is panel.full:
                    full += 1
                elif (name, depth) not in seen:
                    rest = combine([(1, panel.full), (-1, part)])
                    positive(part)
                    positive(rest)
                    seen.add((name, depth))
                    checks += 2
    print(checks, "distinct ordered Gram blocks checked by role and depth")
    print(full, "direct full routes excluded from split test")


if __name__ == "__main__":
    assert __debug__
    main()
