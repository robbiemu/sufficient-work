"""Certify strict positive definiteness by integer congruence and row sums."""
import numpy as np
from panels import Panel, load, REPORT, TASKS, combine


def positive(g):
    small = np.array(g, dtype=np.float64)
    f = np.linalg.inv(np.linalg.cholesky(small)).T
    # These numerical operations propose an integer witness only.
    z = np.rint(f/np.max(np.abs(f))*2**36).astype(np.int64).astype(object)
    assert all(type(v) is int for v in z.flat)
    assert not np.tril(z, -1).any() and min(z.diagonal()) > 0
    a = np.asarray(g, dtype=object)
    assert (a == a.T).all() and all(type(v) is int for v in a.flat)
    b = (z.T @ a) @ z
    assert (b == b.T).all() and all(type(v) is int for v in b.flat)
    assert (2*b.diagonal() > np.abs(b).sum(1)).all()


def main():
    assert __debug__
    report = load(REPORT)
    count = 0
    for task in TASKS:
        panel = Panel(task, report)
        rest = combine([(1, panel.base), (-1, panel.head)])
        for g in [panel.head, rest] + [g for layer in panel.layers for g in layer]:
            positive(g)
            count += 1
    print(f"{count} integer Gram blocks across {len(TASKS)} panels strictly positive definite.")


if __name__ == "__main__":
    main()
