"""Small synthetic checks for a fixed factor proposal and a fresh price bracket."""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "calibration"))
import finite_prices as fp

if not __debug__:
    raise RuntimeError("Assertions required")


def ceil_root(x):
    """Compare squares to locate the first grid point by integer bisection."""
    step = 1 << 96
    right = x.numerator * step * step
    left = x.denominator
    lo, hi = -1, 1
    while left * hi * hi < right:
        hi *= 2
    while hi - lo > 1:
        n = (hi + lo) // 2
        if left * n * n < right:
            lo = n
        else:
            hi = n
    return F(hi, step)


def P(m):
    u = min(F(1), F(347 * (256 * m - 1).bit_length(), 125 * m))
    return 64 * 49 / (F(m, 4) * u)


def sigma2(m, word):
    e, j = divmod(word, 256)
    return 2 * m * F((256 + j) << e, 1 << 136)**2


def check(rows, qcols, yrows, m=128, power=0, a=0, b=0):
    """Each supplied row has 64 entries. Remaining output rows vanish."""
    columns = list(zip(*rows, strict=True))
    assert len(rows) <= m and len(columns) == 64
    assert len(qcols) == len(yrows)
    dot = lambda u, v: sum(x * y for x, y in zip(u, v, strict=True))
    packed = [dot(x, y) for i, x in enumerate(columns) for y in columns[i:]]
    gram = dict(powers=2 * power, numerators=packed)
    sq = [dot(x, x) for x in columns]
    meta = dict(m=m, exponent=2 * power, largest_column_sq=max(sq),
                frobenius_sq=[sum(sq[:32]), sum(sq[32:])],
                small_gram=[float(x * F(2)**(2 * power)) for x in packed])
    q = [x for r in zip(*qcols, strict=True) for x in r]
    proposal = dict(Q=[a, q], X=[b, sum(yrows, [])])
    env = fp.envelope(gram, proposal)
    left = [[dot(row, col) * F(2)**(power-a) for col in qcols] for row in rows]
    y = [[v * F(2)**(-b) for v in r] for r in yrows]
    residual = [[x * F(2)**power - dot(l, [r[j] for r in y]) for j, x in enumerate(row)]
                for row, l in zip(rows, left, strict=True)]
    blocks = lambda v: [sum((dot(r[i:i+32], r[i:i+32]) for r in v), F(0)) for i in (0, 32)]
    A = sum(dot(l, l) for l in left)
    B, H = blocks(y), blocks(residual)
    U = ceil_root(A * max(B)) + 8 * ceil_root(max(H))
    assert env == dict(left=str(A), right=list(map(str, B)), residual=list(map(str, H)), bound=str(U))
    old, new = fp.shifts.screen(meta, 1), fp.require(meta, env)
    E = max(meta["frobenius_sq"]) * F(2)**(2 * power)
    c2 = max(sq) * F(2)**(2 * power)
    v = F(347 * 14, 250 * 64)
    p = P(m)

    def passes(word):
        s = sigma2(m, word)
        return 4 * 127**2 * s >= 8 * v * c2 and all(
            (p+j)**2 * s >= U**2 or (p+j)**2 * s >= j * E for j in range(1, 65))

    w = new["word"]
    assert passes(w) and (w == 0 or not passes(w-1))
    assert F(new["sigma2"]) == sigma2(m, w) and w <= old["word"]
    assert old["payload"] == new["payload"] == 16 + m + 64 * (4*m + 512)
    return meta, gram, old, new


step = F(1, 1 << 96)
for seed in (0, 1, 5, (1 << 96) + 11, 1 << 235):
    for eps in (-1, 0, 1):
        x = (seed * step)**2 + F(eps, 1 << 415)
        if x >= 0:
            assert fp.upper_root(x) == ceil_root(x)
print("14 exact ceiling checks including neighbors of grid squares")

e = [1] + [0]*63
f = e[32:] + e[:32]
u = [1]*32 + [0]*32
v = u[32:] + u[:32]
c = [x+y for x, y in zip(e, f, strict=True)]
for m in (128, 896, 4864):
    _, _, old, new = check([u, v], [], [], m)
    assert old == new
    _, _, old, new = check([u, v], [e, f], [u, v], m)
    bad = fp.require(dict(m=m, exponent=0, largest_column_sq=1, frobenius_sq=[32]*2),
                     dict(bound=str(ceil_root(F(32)))))
    assert bad["word"] < new["word"] < old["word"]
    assert 32 <= (1 + P(m))**2 * F(bad["sigma2"])
    assert (2 + P(m))**2 * F(bad["sigma2"]) < 64 <= (2 + P(m))**2 * F(new["sigma2"])
    print("rows, original, uniform, endpoints only", m, old["word"], new["word"], bad["word"])

for a, b, power in ((-38, 41, -71), (135, -132, 83), (2, 3, -150)):
    rows = [[(j*j + i*j - 2*i) % 17 - 8 for j in range(64)] for i in (1, 2, 9)]
    check(rows, [e, c, c], [u, v, rows[0]], 128, power, a, b)
print("three nonorthogonal proposals with dependent columns and signed exponents")

meta, gram, _, case = check([c], [e], [c])
s = 16 * F(case["step"])
assert 0 < s < 1
optimum = 63 * s**2 + 2 * s
entry = fp.charge(meta, gram, case, "make", None)
for mode in ("exact", "replay"):
    assert fp.charge(meta, gram, case, mode, entry) == entry
weak = fp.job.verify(gram, case, dict(price=0, Q=[0, []], X=[0, []]))
for cert in (entry["trial"]["cert"], weak):
    assert F(cert["lower"]) <= optimum <= F(cert["upper"])
print("rank-one optimum", optimum, "within both brackets, exact and numerical replay passed")

r = [256, 39] + [0]*30
_, _, old, new = check([r+r], [e], [r+r], m=10, power=-8, b=8)
assert old["word"] == new["word"] == 30312 and old != new
print("outside sweep, same word", old["word"], "changes binding", old["binding"], new["binding"])
