"""Independent certificates for the fixed-mask horizon counts and example."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import isqrt, lcm
from pathlib import Path
import gzip
import json


X = Path(__file__).resolve().parents[2]


def example():
    # IDs 0 and 1 switch. IDs 2 to 16 are common winners.
    v = [1046, -954] + [-1]*15 + [1]*47
    left, right = [{k, *range(2, 17)} for k in (0, 1)]
    assert len(v) == 64 and {i for i, t in enumerate(v) if t < 0} == right
    for ids, sign in ((left, 1), (right, -1)):
        c = [F(3 if i in ids else -1, 4) for i in range(64)]
        assert len(ids) == 16 and sum(c) == 0 and dot(c, v) == 1000*sign
        assert -4*(c[0]+c[1]) == -2 and (-24*c[17], -8*c[18]) == (6, 2)

    # d^2 = 4 + r^2 - 4*r*z. For r=6 ambiguity needs d<5.
    # For r=2 it needs d>3. Either reveal always admits a pass.
    large, small = F(4+36-25, 24), F(4+4-9, 8)
    dots = [F(1)] + [F(-1, 9)]*9
    assert sum(z > large for z in dots) == 1 and all(z >= small for z in dots)

    def sphere_tail(z):
        # Integrate the density proportional to (1-z^2)^3 on [-1, 1].
        return F(1, 2)-F(35, 32)*(z-z**3+F(3, 5)*z**5-z**7/7)

    first = F(99, 1000) + sphere_tail(large)/100
    second = sphere_tail(-small)/100
    assert first >= F(99, 1000) > F(1, 100) >= second
    print("two rows, ambiguity", first, second, "expected gap", first-second)


def four_rows():
    # The sign triples divided by sqrt(3) form a regular tetrahedron.
    vertices = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]

    def tails(order):
        result = []
        for h in range(4):
            rest = order[h:]
            high = sum(rest)
            low = max(0, 2*max(rest)-high)
            undecided = 0
            for draw in product(vertices, repeat=h):
                # Multiply all three coordinates by 2 sqrt(3).
                center = [-23]*3
                for r, v in zip(order[:h], draw, strict=True):
                    center = [x+2*r*y for x, y in zip(center, v, strict=True)]
                d2 = dot(center, center)
                yes = d2 >= 12*(high+3)**2 or (low >= 3 and d2 <= 12*(low-3)**2)
                no = high < 3 and d2 < 12*(3-high)**2
                undecided += int(not yes and not no)
            result.append(undecided*4**(3-h))
        return result

    a = tails([6, 4, 4, 2])
    b = tails([6, 4, 2, 4])
    assert a == [64, 16, 16, 7] and b == [64, 16, 16, 6]
    clean = F(999, 1000)**3
    gap = clean*F(sum(a)-sum(b), 64)-(1-clean)
    assert gap > 0
    print("four rows, tails in 64ths", a, b, "mixed gap at least", gap)


def table(source):
    k = source["idx"]
    raw = (X/f"selection/qwen/final-{k:02}.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == source["sha256"]
    data = json.loads(gzip.decompress(raw))
    assert k == data["idx"] and data["subject"] == source["subject"]
    assert len(data["grams"]) == 52
    g = [[None]*68 for _ in range(68)]
    for (i, j), parts in zip(combinations_with_replacement(range(68), 2),
                             zip(*data["grams"], strict=True), strict=True):
        value = 0.
        for part in parts:
            value += part
        a, b = value.as_integer_ratio()
        assert (1 << 64) % b == 0
        g[i][j] = g[j][i] = (a << 64)//b
    return g


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def public(diag, dots, queries):
    # Invert the four-by-four query Gram by row reduction.
    a = [[F(x) for x in row] + [F(i == j) for j in range(4)]
         for i, row in enumerate(queries)]
    for i in range(4):
        assert a[i][i] > 0
        a[i] = [x/a[i][i] for x in a[i]]
        for j in range(4):
            if j != i:
                a[j] = [x-a[j][i]*y for x, y in zip(a[j], a[i], strict=True)]
    den = lcm(*(x.denominator for row in a for x in row[4:]))
    inv = [[int(den*x) for x in row[4:]] for row in a]
    assert all(dot(v, w) == den*(i == j) for i, v in enumerate(inv)
               for j, w in enumerate(queries))
    proj = [[dot(d, v) for v in inv] for d in dots]
    visible = [[dot(d, w) for d in dots] for w in proj]
    residual = [den*z-visible[i][i] for i, z in enumerate(diag)]
    assert min(residual) >= 0
    return den, visible, residual


def horizons(v):
    # v contains squared lengths in common positive units, decreasing.
    # Test both directions at each h with enclosing integer roots.
    lo = [isqrt(z) for z in v]
    hi = [z + (z*z < x) for x, z in zip(v, lo, strict=True)]
    covered = []
    for h in range(1, len(v)):
        yes = hi[0] <= sum(lo[h+1:])
        no = lo[0] > sum(hi[h+1:])
        assert yes != no
        if yes:
            covered.append(h)
    assert covered == list(range(1, len(covered)+1)) and covered
    return len(covered), sum(lo)**2


def moments(matrix, c, d, indices):
    def multiply(v):
        return [sum(matrix[i][j]*v[j] for j in indices) for i in indices]
    a, b = multiply(c), multiply(d)
    return (dot([c[i] for i in indices], a), dot([d[i] for i in indices], b),
            dot([c[i] for i in indices], b))


def signs(visible, hidden, radius2):
    p, q, t = visible
    a, b, w = hidden
    assert min(p, q) > 0 and min(a, b) >= 0
    assert p*q >= t*t and a*b >= w*w
    # Take u along the sum of the hidden offsets and round inward.
    direction = a+b+2*w
    assert direction > 0
    s = F(isqrt((radius2 << 64)//direction), 1 << 32)
    u2 = s*s*direction
    assert u2 <= radius2
    x, y = p+a+2*s*(a+w)+u2, q+b+2*s*(b+w)+u2
    z = t+w+s*direction+u2
    assert z > 0 and 25*z*z > 16*x*y
    # Then set the hidden parts to j/64 and (j-64)/64 times a-b.
    diff = a+b-2*w
    for j in sorted(range(-64, 129), key=lambda j: abs(j-32)):
        k = j-64
        if k*k*a+j*j*b-2*j*k*w > 4096*radius2:
            continue
        x, y, z = 4096*p+j*j*diff, 4096*q+k*k*diff, 4096*t+j*k*diff
        if z < 0 or 25*z*z < 16*x*y:
            return "both", j
    # Complete the square in the free common shift for a rational AM-GM trial.
    for j in range(65, 256):
        lam = F(j, 128)
        scale = 2-F(4, 5)*(lam+1/lam)
        assert scale > 0
        if scale*(2*t-F(4, 5)*(lam*p+q/lam)) > F(9, 25)*diff:
            return "yes", j
    raise ArithmeticError("strict signs not certified")


def panel(source, rows, counts):
    g = table(source)
    den, visible, residual = public([g[i][i] for i in range(64)],
                                    [v[64:] for v in g[:64]], [v[64:] for v in g[64:]])
    for row in rows:
        a, b = row["a"], row["b"]
        assert a.bit_count() == b.bit_count() == 16 and a != b
        c, d = [[3 if m >> i & 1 else -1 for i in range(64)] for m in (a, b)]
        changed = [i for i in range(64) if c[i] != d[i]]
        weighted = {i: c[i]**2*residual[i] for i in range(64) if c[i] == d[i] and residual[i]}
        order = sorted(weighted, key=lambda i: (-weighted[i], i))
        assert order == row["order"] and len(changed) == row["switch"]
        m = len(order)
        h, radius2 = horizons([weighted[i] for i in order])
        stop = row["charged"]-len(changed)
        assert 0 <= stop <= m
        assert row["chain"] == ["both"]*stop + ["yes" if row["truth"] else "no"]
        known = moments(visible, c, d, range(64))
        hidden = tuple(den*x-y for x, y in zip(moments(g, c, d, changed),
                                               moments(visible, c, d, changed), strict=True))
        status, j = signs(known, hidden, radius2)
        assert row["chain"][0] == status
        counts["witnesses"][status, j] += 1
        counts["hist"][m-h-1] += 1
        counts["totals"].update(requests=1, active=m, horizons=m-1, covered=h,
                                within=(stop <= h), common=stop, ceiling=m-h-1,
                                ambiguous=(status == "both"),
                                ambiguous_ceiling=(m-h-1)*(status == "both"))


def replay():
    before = (X/"information/switch.json").read_bytes()
    prior = json.loads(before)
    after = json.loads((X/"information/common.json").read_bytes())
    assert after["switch"] == sha256(before).hexdigest()
    assert prior["radii"][0] == "0" and prior["columns"] == ["one", "trial"]
    counts = {k: Counter() for k in ("totals", "hist", "witnesses")}
    for k, (a, b) in enumerate(zip(prior["panels"], after["panels"], strict=True)):
        assert a["idx"] == b["idx"] == k and a["subject"] == b["subject"]
        cases = [v for v in a["rows"] if v["status"] == "variable"
                 and not v["admissions"][0][1]["answer"]]
        for old, new in zip(cases, b["rows"], strict=True):
            assert all(old[key] == new[key] for key in ("a", "b", "truth"))
        if cases:
            panel(a, b["rows"], counts)
    print("totals", sorted(counts["totals"].items()))
    print("uncovered", sorted(counts["hist"].items()))
    print("witnesses", sorted(counts["witnesses"].items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    example()
    four_rows()
    replay()
