"""Check order-524288 logs, sums, integer margins, and physical counterexamples."""
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
Q = 524287
COLUMNS = ["keys", "fourth", "pairs", "fifth", "sixth", "seventh", "full"]
TOTAL = [23011632135, 5687436668, 407399863507, 8457792, 61, 0, 0]


def require(condition, context):
    if not condition:
        raise ValueError(context)


def read(path):
    *records, end = Path(path).read_text().splitlines()
    words = end.split()
    require(words[:3] == ["core", str(Q), "interval"] and words[5::2] == COLUMNS
            and len(words) == 19, end)
    lo, hi = map(int, words[3:5])
    total = list(map(int, words[6::2]))
    prev = [0]*5
    keys = 0
    per_bucket = []
    for row in records:
        typ, q, *values = row.split()
        t, n, size, pairs, *running = map(int, values)
        inc = [a-b for a, b in zip(running, prev, strict=True)]
        require(typ == "bucket" and int(q) == Q and lo <= t < hi and n > 0 and
                size >= 0 and min(inc) >= 0 and inc[0] == pairs, row)
        keys += size
        per_bucket.append([t, n, size, *inc])
        prev = running
    require(total[0] == keys and total[2:] == prev and total[1] >= 0, end)
    return (lo, hi), per_bucket, total


def bounds(rows):
    t, n, size, pairs, *_ = zip(*rows)
    require(list(t) == list(range(65354, 65717)) and sum(n) == 174763
            and max(n) == 1292, "triple coverage")
    # The aligned search tests every pair of increasing moves at a root.
    tests = 150124302
    max_ties = (1 + isqrt(1 + 8*tests)) // 2
    cap = Q - 3 + 2*max_ties
    require(cap == 558940 and 4096*cap < 2**32 and
            3*max(n)**2*cap**2 < 2**64, "independent pile and pair bounds")
    fan = 6 * max(n)
    _, moves, tried, fifth, sixth, seventh, _ = TOTAL
    require(cap < 2**31 and fan <= 8192 and 6*sum(k*k for k in n)*cap < 2**64,
            "moves")
    require(moves*cap//2 < 2**64 and max(size) <= Q*max(n) < 2**31, "pair bounds")
    row_bound = fan+isqrt(2*fan*max(pairs))
    m = 1 + isqrt(2*max(pairs))
    require(2*max(24000000, row_bound) < 2**31 and m < 2**31, "row sums")
    require(max(tried, fifth, sixth)*m < 2**64 and seventh == 0, "extensions")
    print("buckets", len(rows), "representatives", sum(n), "row bound", row_bound,
          "largest move list at most", m)

def compare(paths=()):
    interval, rows, total = read(HERE / "buckets.txt")
    require(interval == (0, Q) and total == TOTAL, "totals")
    bounds(rows)
    if not paths:
        return
    first = 0
    actual = []
    acc = [0]*7
    for path in paths:
        (lo, hi), block, subtotal = read(path)
        require(lo == first and lo < hi <= Q, (lo, hi))
        first = hi
        actual.extend(block)
        acc = [x+y for x, y in zip(acc, subtotal, strict=True)]
    require(first == Q and actual == rows and acc == total, "split census mismatch")
    print("all buckets and totals agree", *acc)


def examples():
    sys.path.insert(0, str(HERE.parent / "joint-search"))
    from separated import Field
    f = Field(Q)
    lines = (HERE.parent / "joint-search" / "collisions.txt").read_text().splitlines()
    sets = [tuple(map(int, x.split()[2:6])) for x in lines if x.startswith(f"four {Q} ")]
    require(len(sets) == 12 and max(len(set(a) & set(b))
                                    for a, b in combinations(sets, 2)) == 1, "W5")

    def cells(labels):
        pieces = [f.mask]
        for a in labels:
            bits = f.row(a)
            pieces = [u & half for u in pieces for half in (~bits, bits)]
        return tuple(u.bit_count() for u in pieces)

    for a in sets:
        require(cells((*a, 0, 1)) == cells((*a, 1, 0)), a)
    five = (95, 40310, 176195, 200135, 317024)
    for a, b in combinations(five, 2):
        require(f.row(a) & f.row(b) != 0, "mask")
        common = f.row(a) & f.row(b)
        require((common & f.row(0)).bit_count() == (common & f.row(1)).bit_count(),
                "triple tie")
    # Through four can leave a genuine partial match even with no aligned triple.
    x = (0, 1, 164193, 143908, 6871)
    y = (164193, 1, 0, 6871, 143908)
    require(cells(x) == cells(y), "five-row histogram")
    for i, j, k in combinations(range(5), 3):
        slope = (y[j]-y[i])*pow(x[j]-x[i], -1, Q) % Q
        aligned = (y[k]-y[i] - slope*(x[k]-x[i])) % Q == 0
        require(not aligned or pow(slope, (Q-1)//2, Q) != 1, "aligned triple")
    print("six-row swaps", len(sets), "triple-only seven-row obstruction", five)


if __name__ == "__main__":
    compare(sys.argv[1:])
    examples()
