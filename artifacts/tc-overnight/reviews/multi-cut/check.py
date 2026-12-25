"""Independent exact checks. Run with Python 3.11 from the checkout root."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod
from pathlib import Path


def check_inputs():
    entries = Path(__file__).with_name("inputs.sha256").read_text().splitlines()
    for entry in entries:
        expected, filename = entry.split("  ", 1)
        assert sha256(Path(filename).read_bytes()).hexdigest() == expected
    print(f"verified inputs={len(entries)}")


def table():
    # Multiply sequential survival probabilities. Build the sign counts by recurrence.
    for d, m, a, u, expected in (
        (2, 21, 8, 26, (F(116928261, 122756480), 303603, 839, 23800, 22)),
        (3, 25, 12, 34, (F(77520, 82861), 129992341081, 1499, 285076, 16)),
    ):
        b = d + sum(range(1, d + 1))
        survival = prod(F(a - i, m - i) for i in range(b))
        avoidance = prod(1 - F(u + 1, j) for j in range(64 - a, 64 - m, -1))
        flags = 1 + sum(2 * i for i in range(1, a + 1))
        if d == 3:
            flags = prod(2 * j for j in range(a + 2, a + d + 2))
        ratio = flags * avoidance / survival
        vertices = comb(m + d + 1, d)
        z = [[1] * (d + 1)]
        for _ in range(vertices - 1):
            prev = z[-1]
            z.append([1] + [x + 2 * y for x, y in zip(prev[1:], prev)])
        words = 1 + sum(2 * z[vertices - 1 - i][d - i] for i in range(d + 1))
        packets = comb(64, m) * words ** (64 - m)
        bits = (packets - 1).bit_length()
        direct = 64 + 2 * vertices * (64 - m)
        assert (ratio, words, bits, direct) == expected[:-1]
        assert ratio < 1 and 1 / (1 - ratio) < expected[-1]
        print(f"d={d} ratio={ratio} saved={64-m-u} words={words} bits={bits} direct={direct}")


def nested():
    # Every color sequence, including all prefixes along any adaptive two-color path.
    stopped = Counter()
    for colors in product(range(2), repeat=7):
        history = [[], []]
        x = y = F(1, 8)
        scale = F(1, 128)
        for step, color in enumerate(colors, 1):
            assert x > 0 and y > 0 and x + y < 1
            bank = [(2*i, -1, y - 2*i*x - (i*i + F(1, 2))*scale) for i in (1, 2, 3)]
            old = history[color]
            if len(old) == 3:
                for label, rows in enumerate([bank] + old):
                    values = [a*x + b*y + c for a, b, c in rows]
                    assert all(values)
                    assert [v > 0 for v in values] == [i == label for i in (1, 2, 3)]
                stopped[step] += 1
                break
            old.append(bank)
            j = len(old)
            x += j * scale
            y += (j*j - 1) * scale
            scale /= 512
        else:
            raise AssertionError("no common packet")
    print(f"nested color strings={sum(stopped.values())} stop histogram={sorted(stopped.items())}")


@cache
def probe_bins(v):
    # Within one surviving interval only the internal cuts distinguish replies.
    options = []
    for mask in range(1 << v):
        probes = [i for i in range(v) if mask >> i & 1]
        replies = Counter(tuple(i < p for i in probes) for p in range(v + 1))
        options.append((len(probes), {size - 1 for size in replies.values()}))
    return options


@cache
def minimax(x, y, rounds):
    if x == y == 0:
        return 0
    if rounds == 0:
        return float("inf")
    return min(a + b + max(minimax(i, j, rounds - 1) for i, j in product(left, right))
               for a, left in probe_bins(x) for b, right in probe_bins(y))


def balanced(v, rounds):
    for cap in range(v + 1):
        q, j = divmod(cap, rounds)
        if (q + 1)**(rounds - j) * (q + 2)**j >= v + 1:
            return cap
    raise AssertionError("missing cap")


def rounds():
    checks = 0
    for x, y, r in product(range(6), range(6), range(1, 5)):
        assert minimax(x, y, r) == balanced(x, r) + balanced(y, r)
        checks += 1
    print(f"two independent prefix groups minimax checks={checks}")


# Use independent line intersections and sign assignments, including a public edge,
# a zero form, a repeated line and several lines concurrent at (1/4, 1/4).
ROWS = ((2, 0, -1), (1, -1, 0), (2, -2, 0), (4, 0, -1), (0, 4, -1),
        (2, 2, -1), (1, 0, 0), (0, 0, 0), (1, 2, -1))
DOMAIN = ((1, 0, 0), (0, 1, 0), (-1, -1, 1))
N = len(ROWS)


def value(line, p):
    a, b, c = line
    return a * p[0] + b * p[1] + c


def edge(p, q):
    return p[1] - q[1], q[0] - p[0], p[0]*q[1] - p[1]*q[0]


def triangulate(mask):
    cuts = [row for i, row in enumerate(ROWS) if mask >> i & 1 and any(row[:2])]
    points = set()
    for (a, b, c), (u, v, w) in combinations(cuts + list(DOMAIN), 2):
        det = a*v - b*u
        if det:
            p = F(b*w - c*v, det), F(c*u - a*w, det)
            if all(value(line, p) >= 0 for line in DOMAIN):
                points.add(p)
    signs = {p: tuple(value(row, p) for row in cuts) for p in points}
    triangles = set()
    area = 0
    for pattern in product((-1, 1), repeat=len(cuts)):
        poly = {p for p in points if all(s*x >= 0 for s, x in zip(pattern, signs[p]))}
        if len(poly) < 3:
            continue
        first = min(poly)
        def angle(p):
            dx = p[0] - first[0]
            return (False, (p[1] - first[1]) / dx) if dx else (True, 0)
        rest = sorted(poly - {first}, key=angle)
        for p, q in zip(rest, rest[1:]):
            delta = value(edge(first, p), q)
            assert delta > 0 and (first, p, q) not in triangles
            area += delta
            triangles.add((first, p, q))
    assert area == 1 and len(triangles) <= 1 + mask.bit_count() * (mask.bit_count() + 1)
    return triangles


def conflict(values):
    return any(v < 0 for v in values) and any(v > 0 for v in values)


def select(triangle, t):
    # Choose at a symbolic perturbation. Test trit-based decisions at t itself.
    center = (F(1, 3), F(1, 3))
    active = []
    for i in range(3):
        line = edge(triangle[i-2], triangle[i-1])
        w = value(line, t)
        polynomial = (w, value(line, center) - w, *line[:2])
        if next(c for c in polynomial if c) < 0:
            return None
        if w > 0:
            active.append(i)
    assert active
    crossing = 0
    for j, row in enumerate(ROWS):
        vals = [value(row, p) for p in triangle]
        kept = [vals[i] for i in active]
        if not conflict(kept):
            assert any(x > 0 for x in kept) == (value(row, t) > 0)
        if conflict(vals):
            crossing |= 1 << j
    return crossing


def supports(catalog):
    # Intersect across every intermediate sample for each base of five.
    checked = 0
    for mask, triangles in catalog.items():
        if mask.bit_count() <= 5:
            continue
        saved = set()
        ids = (i for i in range(N) if mask >> i & 1)
        for base in combinations(ids, 5):
            small = sum(1 << i for i in base)
            common = set(triangles)
            for sub, family in catalog.items():
                if sub & mask == sub and sub & small == small:
                    common &= family
            saved |= common
        assert saved == triangles
        checked += len(triangles)
    return checked


def geometry():
    catalog = {mask: triangulate(mask) for mask in range(1 << N)}
    checked = supports(catalog)
    all_triangles = set.union(*catalog.values())
    queries = sorted({p for tri in all_triangles for p in tri} | {(F(1, 3), F(1, 3))})
    backward = 0
    peak = F(0)
    for t in queries:
        candidates = {tri: select(tri, t) for tri in all_triangles}
        selected = {}
        totals = Counter()
        for mask, tris in catalog.items():
            one, = [tri for tri in tris if candidates[tri] is not None]
            crossing = candidates[one]
            assert not crossing & mask
            selected[mask] = crossing
            totals[mask.bit_count()] += crossing.bit_count()
        for mask in catalog:
            deletions = sum(bool(selected[mask ^ (1 << i)] & (1 << i))
                            for i in range(N) if mask >> i & 1)
            assert deletions <= 5
            backward += 1
        for m in range(N):
            ratio = F(totals[m], comb(N, m + 1))
            assert ratio <= 5
            peak = max(peak, ratio)
    print(f"planar masks={len(catalog)} supported occurrences above five={checked}")
    print(f"boundary and interior queries={len(queries)} sample-query checks={backward} "
          f"peak mean critical deletions={peak}")


if __name__ == "__main__":
    check_inputs()
    table()
    nested()
    rounds()
    geometry()
