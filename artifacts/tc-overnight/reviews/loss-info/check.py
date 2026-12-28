"""Independent exact W4A8 checks. Run with Python 3.11 from the project root."""
from bisect import bisect_left
from itertools import permutations
from math import factorial
from pathlib import Path
from random import Random


# Integer units are 2^-133 for inputs, 2^-266 for products and 2^-532 for losses.
def unit(e):
    return 1 << (133 + e)


def grid(fraction_bits, max_exponent, shift):
    n = 1 << fraction_bits
    return [v << shift for v in range(n)] + [
        v << (shift + e - 1) for e in range(1, max_exponent+1)
        for v in range(n, 2*n)]


BF = set(grid(7, 254, 0))
HALF = grid(10, 30, 109)
U, V = unit(-24), unit(15)
MAX_SCALE = 65504 * unit(0)


def encode(row, div):
    assert all(abs(v) in BF for v in row)
    peak = max(map(abs, row)) or div * unit(0)
    i = bisect_left(HALF, (peak + div - 1) // div)
    i = min((j for j in (i-1, i) if 1 <= j < len(HALF)),
            key=lambda j: (abs(peak - div*HALF[j]), j % 2))
    scale = HALF[i]

    def code(x):
        q, r = divmod(abs(x), scale)
        q += (2*r > scale or (2*r == scale and q % 2 == 1))
        return min(q, 127 if div == 127 else 7) * (-1 if x < 0 else 1)

    return scale, tuple(map(code, row))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def decoded(w, x):
    return w[0]*x[0]*dot(w[1], x[1])


# Collapse coordinates with zero weight. The anchors force the same A8 scale
# in each slice and after concatenation. Include all columns, even padding.
low = (0, -U, 0, 0)
high = (0, 0, unit(22), unit(24))
rows = [(21*U//2, U, 0, 0, w) for w in (unit(-133), unit(-25))]
rows += [(7*V, 0, V, 0, w) for w in (unit(2), unit(-3), unit(13))]
rows += [(0, 0, 7*V, 0, unit(13))]
tick = 1 << (532 - 313)
step = 2047 << (532 - 97 - 10)
K = 48*7*2047 << (532 + 167 - 10)
full = (1 << 488) - 1


def H(z):
    return (z % (1 << 216))*tick + (z >> 216)*step


def invert(value):
    upper, rem = divmod(value, step)
    lower, tiny = divmod(rem, tick)
    assert tiny == 0 and 0 <= lower < 1 << 216 and 0 <= upper < 1 << 272
    return (upper << 216) + lower


# For each digit retain a direct pair of squared errors for every legal value.
cells = []
ranks = {}
tested = 0
for row_id, row in enumerate(rows):
    weights = [encode(row, div) for div in (7, 8)]
    assert all(q[-1] == 0 for s, q in weights)
    assert [s for s, q in weights] == ([2*U, U] if row_id < 2 else [V, 7*V//8])
    for col in range(32):
        anchor = low if col < 14 else high

        def losses(x):
            a = anchor + (x,)
            enc = encode(a, 127)
            assert enc[0] == (U if col < 14 else MAX_SCALE)
            if col < 14:
                assert abs(x) <= U
            y = dot(row, a)
            q0, q1 = (decoded(w, enc) for w in weights)
            difference = 0
            if row_id < 2 and col < 14:
                difference = U**2
            if row_id >= 2 and col >= 14:
                difference = (7 if row_id == 5 else 1)*8*V*MAX_SCALE
            assert q0-q1 == difference
            errors = ((y-q0)**2, (y-q1)**2)
            return enc, tuple(e*(48 if row_id == 5 else 1) for e in errors)

        if row_id == 5 and col == 14:
            for r in [128, *range(-128, -256, -1)]:
                enc, ranks[r] = losses(r*unit(120))
                assert enc[1] == (0, 0, 64, 127, 127 if r > 0 else -127)
            continue
        j = col if row_id < 2 else col-14
        first, width, bias, stride = 0, 0, 0, 0
        if row_id < 3 and 0 <= j < (14 if row_id < 2 else 18):
            first, stride = 108*row_id + 8*j, unit(-133 + 8*j)
            width = 4 if row_id < 2 and j == 13 else 8
        if row_id in (3, 4) and 0 <= j < (16 if row_id == 3 else 3):
            first, stride = ((360 + 7*j, unit(16 + 7*j)) if row_id == 3
                             else (472 + 7*j, unit(112 + 7*j)))
            width = 2 if first == 486 else 7
            bias = stride//2 if first in (465, 486) else 128*stride
        enc0, (a, b) = losses(bias)
        assert enc0[1][-1] == (127 if bias else 0)
        table = []
        for d in range(1 << width):
            enc, (x, y) = losses(bias + stride*d)
            assert enc == enc0
            assert y-x-(b-a) == H(d << first)
            table.append((x, y))
        cells.append((first, width, table))
        tested += len(table) if width else 0
assert sorted(bit for start, width, _ in cells for bit in range(start, start+width)) == list(range(488))
print(tested, "tile digit cases checked, with all", len(ranks), "signed rank values")


def tile(z, r):
    pairs = [t[(z >> pos) % (1 << w)] for pos, w, t in cells]
    return tuple(map(sum, zip(ranks[r], *pairs)))


a, b = tile(0, 128)
R = b - a - 128*K
assert abs(R) < 5*K and H(full) < step << 272 < K and 128*H(full) < 98*K
assert H(1) == tick and H(1 << 216) > H((1 << 216)-1)
print("R/K scaled by 10^6, rounded down", R*10**6//K)


# The p coordinate forces both weight scales to saturate. Check the exact
# and decoded contribution separately for every digit of a 519-bit root.
root_parts = []
for pos in [*range(0, 400, 8), *range(400, 519, 7)]:
    e = pos - 266
    width = 8 if pos < 400 else 7
    s = min(127, e+133 if width == 8 else e-16)
    step_x = unit(e-s)
    w = (unit(127), 0, 0, 0) + ((unit(s),) if width == 8 else (unit(s), -unit(s)))
    q = encode(w, 7)
    assert q == encode(w, 8) and q[0] == MAX_SCALE
    parts = []
    for d in range(1 << width):
        x = high + ((d*step_x,) if width == 8 else ((128+d)*step_x, 128*step_x))
        qa = encode(x, 127)
        if not d:
            reference = qa
        assert qa == reference and qa[0] == MAX_SCALE and decoded(q, qa) == 0
        assert qa[1][4:] == ((0,) if width == 8 else (127, 127))
        assert dot(w, x) == d << pos
        parts.append(dot(w, x))
    root_parts.append((pos, parts))
print(sum(len(t) for pos, t in root_parts), "offset digit cases checked")


def offset(roots):
    assert len(roots) == 4
    value = 0
    for z in roots:
        assert 0 <= z < 1 << 519
        y = sum(t[(z >> pos) % len(t)] for pos, t in root_parts)
        assert y == z
        value += y*y
    assert 0 <= value < 1 << 1038
    return value


def widths(m, k):
    extra = 2*(k-1).bit_length()
    return 1046 + (32*m-1).bit_length() + extra, 517 + extra


for line in Path("artifacts/tc-overnight/shared/test_information.txt").read_text().splitlines():
    if line.startswith("groups "):
        g, k, mask, both, sufficient = map(int, (x for x in line.split() if x.isdigit()))
        assert 1 <= g <= 128 and k >= 6*g + 88
        n = factorial(g) << (1038 + 488*g)
        assert mask == (n-1).bit_length()
        assert both == ((n << (1038 + 488*g))-1).bit_length()
        ew, dw = widths(64*g, k)
        assert sufficient == 2*(ew + g*dw)

largest = max(BF)
assert encode((largest,), 7) == encode((largest,), 8)
assert encode((unit(19),), 7) == encode((unit(19),), 8)
assert 32*(largest**2 - 7*127*MAX_SCALE**2)**2 < 1 << widths(1, 1)[0]
print("Width examples and largest finite scalar passed")


def cost_pairs(first_words, second_words, perm):
    f = [tile(z, 128) for z in first_words]
    s = [tile(z, -128-r) for z, r in zip(second_words, perm, strict=True)]
    for i, r in enumerate(perm):
        gain, price = f[i][1]-f[i][0], s[i][0]-s[i][1]
        assert gain == 128*K + R + H(first_words[i]) and gain > 123*K
        assert price == (128+r)*K - R - H(second_words[i]) and price > 0
    assert sorted(range(len(s)), key=lambda i: s[i][0]-s[i][1]) == sorted(
        range(len(s)), key=perm.__getitem__)
    return f, s


def check_oracle(first, second, perm, v1, v2):
    g = len(perm)
    ew, dw = widths(64*g, 6*g+88)
    f, s = cost_pairs(first, second, perm)

    def costs(table, v):
        baseline = v + sum(x for x, y in table)
        delta = [y-x for x, y in table]
        assert baseline < 1 << ew
        assert all(d % tick == 0 and abs(d // tick) < 1 << (dw-1) for d in delta)
        fixed = baseline - sum(max(0, -d) for d in delta)
        assert fixed >= 0
        for m in range(1 << g):
            value = v + sum(t[(m >> i) & 1] for i, t in enumerate(table))
            assert value == baseline + sum(d for i, d in enumerate(delta) if (m >> i) & 1)
            assert value == fixed + sum(max(0, d if (m >> i) & 1 else -d)
                                       for i, d in enumerate(delta))
            yield value

    pairs = list(zip(costs(f, v1), costs(s, v2)))

    def answers(b):
        # One in the actual recipe mask selects /8.
        best = min((x for x, y in pairs if y <= b), default=None)
        return [(i, x) for i, (x, y) in enumerate(pairs) if y <= b and x == best]

    if g == 2 and first == second == [0, 0]:
        mid = pairs[1][1]  # rank 1 alone changed to /7
        assert [m for m, x in answers(mid)] == [1, 2]
        assert len(answers(mid-1)) == 1
        # Change the first offset from one tick to a large square.
        new_pairs = list(zip(costs(f, v2), costs(s, v2)))
        assert new_pairs == [(x+(v2-v1), y) for x, y in pairs]

    # Search using only the returned mask or infeasibility. Prices of the
    # first objective are needed only after the thresholds are located.
    seen = {}
    for j in range(g+1):
        lo, hi = -1, 1 << ew
        while lo+1 < hi:
            b = (lo+hi)//2
            candidate = answers(b)
            if candidate and g - candidate[-1][0].bit_count() >= j:
                hi = b
            else:
                lo = b
        assert all(g-m.bit_count() < j for m, x in answers(hi-1))
        [(mask, value)] = answers(hi)
        assert mask == sum(1 << i for i, r in enumerate(perm) if r >= j)
        if not j:
            base_price, base_budget = value, hi
        else:
            i = (mask ^ prev_mask).bit_length() - 1
            first_z = invert(prev_value - value - 128*K - R)
            second_z = invert((127+j)*K - R - (hi-prev_budget))
            seen[i] = (first_z, second_z, j-1)
        prev_mask, prev_value, prev_budget = mask, value, hi
    assert [seen[i] for i in range(g)] == list(zip(first, second, perm))
    assert base_price - sum(tile(z, 128)[1] for z, _, r in seen.values()) == v1
    assert base_budget - sum(tile(z, -128-r)[1] for _, z, r in seen.values()) == v2
    return g+1


rng = Random(51823)
v1 = offset([0, 0, 0, 1])
v2 = offset([0, 0, 0, (1 << 519)-1])
count = check_oracle([0], [1], (0,), v1, v2)
count += check_oracle([0, 0], [0, 0], (0, 1), v1, v2)
for perm in permutations(range(3)):
    count += check_oracle([full, 0, 1], [1, 0, full], perm, v2, v1)
for g in (4, 6):
    count += check_oracle([rng.getrandbits(488) for _ in range(g)],
                          [rng.getrandbits(488) for _ in range(g)],
                          rng.sample(range(g), g), v1, offset([rng.getrandbits(518) for _ in range(4)]))
print(count, "threshold recoveries and a two-mask tie between thresholds passed")
cost_pairs([0, full]*64, [full, 0]*64, tuple(reversed(range(128))))
print("All 128 ranks passed the gain and price checks")
