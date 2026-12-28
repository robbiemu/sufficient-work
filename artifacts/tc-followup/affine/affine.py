"""Common input checks and the mask plus sorted-switches implementation."""
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isfinite, sqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions required")
HERE = Path(__file__).resolve().parent
OLD = HERE.parent.parent / "tc-overnight"
INPUTS = HERE / "inputs.sha256"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


for line in INPUTS.read_text().splitlines():
    expected, name = line.split("  ")
    assert digest(HERE / name) == expected, name

sys.path.insert(0, str(OLD / "t"))
import cut_cached

GRID = tuple(F(j, 256) for j in range(257))
assert GRID == cut_cached.GRID
KINDS = ("normalized", "raw")


def load(idx):
    ref = OLD / "t/panels" / f"final-{idx:02d}.json"
    panel = read(ref)
    request = read(OLD / "t/four" / f"four-{idx:02d}.json")
    assert request["canonical"] == digest(ref)
    assert request["idx"] == idx and panel["subject"] == request["subject"]
    return panel, request


def table(panel, request, kind, mode="full"):
    """Return 64 rows at a common power-of-two scale for one mode and contract."""
    assert kind in KINDS
    anchors = []
    norms = panel[mode]["rows"]
    dots = request["dots"][mode]
    assert len(norms) == len(dots) == 64
    for row, d in zip(norms, dots, strict=True):
        assert len(d) == 5 and all(map(isfinite, d))
        if kind == "normalized":
            assert row[0] > 0 and isfinite(row[0])
            z = sqrt(row[0])
            values = [x / z for x in d[1:]]
            assert all(map(isfinite, values))
        else:
            values = d[1:]
        anchors.append([v.as_integer_ratio() for v in values])
    scale = max(q for row in anchors for p, q in row)
    return tuple(tuple(p * (scale // q) for p, q in row) for row in anchors), scale


def bank(panel, request, kind):
    tab, _ = table(panel, request, kind)
    sums = tuple(map(sum, tab))
    return tuple(tuple((a, 4 * v[j] - a) for v, a in zip(tab, sums, strict=True))
                 for j in range(4))


def valid(rows, initial, order):
    """Check the sparse packet by endpoint tests and integer products, without sorting."""
    if type(initial) is not int or initial < 0 or initial >> len(rows):
        return False
    need = 0
    for i, (a, b) in enumerate(rows):
        if (initial >> i) & 1 != (a > 0):
            return False
        if (a > 0) != (a + b > 0):
            need |= 1 << i
    prev = None
    for i in order:
        if type(i) is not int or not 0 <= i < len(rows) or not (need >> i) & 1:
            return False
        need ^= 1 << i
        a, b = rows[i]
        # For a switch the crossing is |a|/|b|. Falling precedes rising.
        x, y, rise = abs(a), abs(b), b > 0
        if prev is not None:
            u, v, after = prev
            if (u * y, after) > (x * v, rise):
                return False
        prev = x, y, rise
    return need == 0


def packet(rows):
    initial = sum(1 << i for i, (a, _) in enumerate(rows) if a > 0)
    order = tuple(i for _, _, i in cut_cached.events(rows))
    assert valid(rows, initial, order)
    return initial, order


def sparse(rows):
    initial, order = packet(rows)

    def evaluate(t):
        p, q = t.numerator, t.denominator
        lo, hi = 0, len(order)
        while lo < hi:
            mid = (lo + hi) // 2
            i = order[mid]
            a, b = rows[i]
            if (a * q + b * p > 0) != ((initial >> i) & 1):
                lo = mid + 1
            else:
                hi = mid
        return initial ^ sum(1 << i for i in order[:lo])

    return evaluate


BUILDERS = dict(cut_cached.BUILDERS, sparse=sparse)
METHODS = tuple(BUILDERS)


def mask_hash(masks):
    return sha256(b"".join(v.to_bytes(8, "little") for v in masks)).hexdigest()


def bank_hash(rows):
    return sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()
