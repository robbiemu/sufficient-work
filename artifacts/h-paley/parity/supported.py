"""Check the oriented extension census against stored and physical row data."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import sys

from certificate import HERE, require
from levels import Field


def direct(p):
    """No rational transport or triple table. Keep the border in every product."""
    f = Field(p)
    lists = defaultdict(list)
    common = (p, 0, 1)
    for x in range(2, p):
        if f.T(0, x) == f.T(1, x) == 1:
            lists[f.W((*common, x))].append(x)
    for t, level in sorted(lists.items()):
        stats = [Counter() for _ in range(4)]
        hits = 0
        for x, y in combinations(level, 2):
            if f.T(x, y) < 0:
                x, y = y, x
            r = y * pow(x, -1, p) % p
            count = 0
            for b in range(2, p):
                if b in (x, y) or f.T(b, x) != f.T(b, y):
                    continue
                if all(f.W((i, j, b, x)) == f.W((i, j, b, y))
                       for i, j in combinations(common, 2)):
                    count += 1
            hits += count
            for j in range(min(count, 3)+1):
                stats[j][r] += 1
        row = [p, t, len(level), hits]
        for counts in stats:
            peak = max(counts.values(), default=0)
            least = min((r for r, d in counts.items() if d == peak), default=0)
            row.extend((sum(counts.values()), peak, least,
                        sum(d**3 for d in counts.values()), sum(d**4 for d in counts.values())))
        yield row


def compare(subset, raw):
    fields = defaultdict(list)
    table = {}
    rows = [list(map(int, s.split())) for s in (HERE / "supported.txt").read_text().splitlines()]
    require(len(rows) == 653, "expected level count")
    for row, line in zip(rows, raw.read_text().splitlines(), strict=True):
        p, t, n, total = row[:4]
        require(len(row) == 24 and (p, t) not in table, row)
        fields[p].append(row)
        table[p, t] = row
        a, b, c, _, peak, pairs, _, cubes, fourths = map(int, line.split())
        require((p, t, n, row[5], 2*row[4], 2*row[7], 2*row[8]) ==
                (a, b, c, peak, pairs, cubes, fourths), (p, t, "raw"))
        require(row[4] >= row[9] >= row[14] >= row[19] and
                row[9]+row[14]+row[19] <= total, (p, t, "support"))
        for j in (0, 5, 10, 15):
            m, high, r, u, v = row[j+4:j+9]
            require((0 <= m <= u <= v <= high*u) and
                    (0 < high <= m and 1 < r < p or m == high == r == 0), (p, t, j))
    for p in (31, 127, 191):
        require(fields[p] == list(direct(p)), (p, "physical"))
    checked = set()
    for line in subset.read_text().splitlines():
        kind, *parts = line.split()
        p, t, *values = map(int, parts)
        row = table[p, t]
        if kind == "supported":
            j, m, high, u, v = values
            require(j in range(4) and (p, t, j) not in checked, line)
            start = 4+5*j
            require(row[start:start+5] == [m, high, row[start+2], u, v], line)
            checked.add((p, t, j))
        elif kind == "peak":
            require(values[:2] == [row[6], row[5]], line)
            if p in (131071, 524287):
                require(values[2:] == [0, 0, 0], line)
        else:
            require(kind == "extensions" and values == [row[3]], line)
    require(len(checked) == 36, "nine levels")
    for p, group in fields.items():
        print(p, *[sum(row[i] for row in group) for i in (4, 9, 14, 19)],
              *[max(row[i] for row in group) for i in (15, 20, 17, 23)],
              *[sum(row[i] for row in group) for i in (17, 23)])


if __name__ == "__main__":
    compare(*(Path(s) for s in sys.argv[1:]))
