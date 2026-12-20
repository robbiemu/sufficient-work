"""Reconstruct round_checks.py's forced completion as a compact tree.

Run with python3 -B round_composition_check.py path/to/round_checks.py
using Python 3.10+ for int.bit_count() in the supplied replay.
"""

from runpy import run_path
from sys import argv

from compact_check import Node


def main(path):
    data = run_path(path)
    h, R, C, n = (data[k] for k in ("h", "R", "C", "n"))
    assert (h, R, C, n) == (4, 64, 16, 1024)
    V = range(h)
    H = Node()

    def H4(labels=range(4)):
        return Node(H, [H, H], cp=[2 * (v % 2) + v // 2 for v in labels])

    G = H4()
    outer = Node(G, [G] * h, cp=[h * (v % h) + v // h for v in range(C)])
    children, cp = [], [None] * n
    for c in range(C):
        slopes = []
        for w in V:
            blocks = []
            for z in V:
                key = c, w, z
                if key in data["groups"]:
                    u, labels = data["groups"][key]
                    # At h=4 each switch interchanges two Walsh labels.
                    actual = [
                        v ^ u if (key, j % 2) in data["flips"] else v for j, v in enumerate(labels)
                    ]
                    blocks.append(H4(actual))
                    for j, col in enumerate(data["pools"][key]):
                        cp[col] = c * R + w * h * h + z * h + j
                else:
                    blocks.append(G)
            rp = [h * data["pi"](w, s) + s // h for s in range(h * h)]
            slopes.append(Node(G, blocks, rp=rp))
        rp = [h * (s % (h * h)) + s // (h * h) for s in (data["perm"][c][a] for a in range(R))]
        children.append(Node(G, slopes, rp=rp))
    for col, (c, e) in data["ordinary"].items():
        u, w = e % h, e // (h * h)
        z = (e // h % h) ^ data["mul"](w, u)
        cp[col] = c * R + w * h * h + z * h + u
    tree = Node(outer, children, cp=cp)
    bits = [sum(1 << j for j, a in enumerate(row) if a < 0) for row in tree.A]
    assert bits == data["forced"]
    x = [[1] * (n // 2) + [0] * (n // 2)]
    mask, out = tree.select(x, [[1] * n])
    peak = max(map(abs, out[0]))
    # ln(4096) = 12 ln(2) > 6. This is an empirical check for one bank.
    assert peak * peak <= 6 * n
    print("exact match of all forced entries", n * n)
    print(
        "lambda = log(2), active columns",
        sum(x[0]),
        "mask negatives",
        mask.count(-1),
        "unnormalized peak",
        peak,
    )


if __name__ == "__main__":
    main(argv[1])
