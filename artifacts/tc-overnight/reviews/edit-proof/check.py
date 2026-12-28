"""Exact small cases for the angle proof. Run from the project root."""
import ast
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
for line in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
    digest, filename = line.split("  ")
    assert sha256(Path(filename).read_bytes()).hexdigest() == digest, filename

rho = F(4, 5)
a = (F(1), F(0))
b = (rho, F(3, 5))


def dot(x, y):
    return sum(i*j for i, j in zip(x, y, strict=True))


def norm2(x):
    return dot(x, x)


def move(x, y, r=1):
    return tuple(i+r*j for i, j in zip(x, y, strict=True))


def sign(q):
    return (q > 0) - (q < 0)


def direct(x, y, target=rho):
    if not norm2(x)*norm2(y):
        return None
    if dot(x, y) <= 0:
        return -1
    return sign(dot(x, y)**2 - target**2*norm2(x)*norm2(y))


def one_ball(t, radius, B, kind):
    """Parallel anchors of lengths 1,B. Return the comparison with 4/5.

    Use actual 2D normals, then remove their shared radical by squaring.
    kind = 1 represents equal signs, kind = -1 represents opposite signs.
    """
    n = (0, -1)
    m = (-b[1], b[0])
    direction = move((0, t-1), m, kind*t)
    h = norm2(direction)
    p, q = radius*dot(n, direction), kind*radius*dot(m, direction)/B
    assert h > max(p*p, q*q)
    if p+q <= 0 or rho*h+p*q < 0:
        return 1
    return sign((h-p*p)*(h-q*q) - (rho*h+p*q)**2)


# Opposite vectors with a nonzero component outside the anchor plane.
x = (F(1, 10), F(-3, 10), F(1, 10))
y = tuple(-i for i in x)
assert norm2(move(x, a+(0,), -1)) == norm2(move(y, b+(0,), -1)) == F(91, 100)
assert direct(x, y) == direct(x[:2], y[:2]) == -1
assert dot(x[:2], a) == dot(y[:2], b) == F(1, 10)
xx, yy = (F(2, 25), F(-3, 10)), y[:2]
assert norm2(move(xx, a, -1)) < 1 and direct(xx, yy) == -1
assert xx[0]*yy[1] < xx[1]*yy[0]  # signed opening just past pi

# At first the clockwise displacement is exactly its lower endpoint.
x, y = (F(16, 25), F(12, 25)), (0, F(3, 5))
dx, dy = move(x, a, -1), move(y, b, -1)
assert norm2(dx) == F(9, 25) and dot(dx, x) == 0
assert norm2(dy) == F(16, 25) and direct(x, y) == -1
n, m = (F(12, 37), F(-35, 37)), (F(-153, 185), F(104, 185))
assert norm2(n) == norm2(m) == 1 and dot(n, m) == -rho
assert dot(n, a) == -dot(m, b) == F(12, 37)
assert dot(n, dx)/2 < 0 < (dot(n, dx)+dot(m, dy))/2
xx, yy = move(a, dx, F(1, 2)), move(b, dy, F(1, 2))
assert direct(xx, yy) == -1 and min(dot(n, xx), dot(m, yy)) > 0
assert direct((F(9, 25), F(12, 25)), (rho, 0)) == -1  # reversed
print("Projected antipodes, wrapping, strict split after shrinking, reversed opening passed")

# Common edits. Independently optimize the sine over the ball about a.
B = F(11, 4)
ts = (F(0), F(1, 5), F(1, 2), F(1))
e = (F(-135, 212), F(-84, 212))
assert norm2(e) == F(9, 16)
for r in (F(7, 10), F(3, 4), F(19, 25)):
    expected = sign(b[1]*(B-r*r) - (B-1)*r)
    cmp = [one_ball(t, r, B, 1) for t in ts]
    assert cmp == [1, expected, 1, 1]
    assert direct(move(a, e, 4*r/3), move((B, 0), e, 4*r/3)) == expected
    print(f"Common radius {r}, signs at 0,1/5,1/2,1 = {cmp}, direct = {expected}")
assert (16*F(7, 10))**2 > 265*b[1]**2  # clipping the second projection loses this pass
for r, expected in ((F(1, 3), 0), (F(17, 50), -1)):
    assert direct((1, r), (1, -r)) == one_ball(F(1, 2), r, 1, -1) == expected
assert direct((0, 0), a) is None
assert direct(a, b) == direct(a, (F(16, 25), F(12, 25))) == 0
print("Opposite edits, zero output, initial and one-sided equality passed")

# Compare normalized support derivatives using the increasing map z -> z|z|.
count = 0
for c, s in ((rho, b[1]), (F(7, 25), F(24, 25)), (F(99, 101), F(20, 101))):
    for k in (1, -1):
        n, m = (0, -1), (-k*s, k*c)
        prev_left, prev_right = 1, -1
        for i in range(33):
            u, v = F(32-i, 32), F(i, 32)
            direction = (-v*k*s, -u+v*k*c)
            h2 = norm2(direction)
            assert h2 == u*u+v*v-2*k*c*u*v > 0
            l, h = dot(n, direction), dot(m, direction)
            assert (l, h) == (u-k*c*v, v-k*c*u)
            left, right = l*abs(l)/h2, h*abs(h)/h2
            assert left <= prev_left and right >= prev_right
            prev_left, prev_right = left, right
            count += 1
print(f"Exact support and monotonicity checks passed for {count} weights and signs")

# Both axis intervals and both ellipses active at equal positive weights.
n, m = (F(-3, 5), F(-4, 5)), (F(-3, 5), F(4, 5))
assert dot(n, m) == F(-7, 25)
for p in (F(1, 5), F(21, 100), F(11, 50)):
    dx = move((F(-1, 4), F(-3, 10)), n, p)
    dy = move((F(-1, 4), F(3, 10)), m, p)
    assert dot(n, dx) == dot(m, dy) == p+F(39, 100)
    assert direct(move(a, dx), move(a, dy), F(7, 25)) == sign(F(3, 5)-dot(n, dx))
print("Mixed four-category support below, at and above the trial opening passed")

# Run only the pinned scalar code under test. Skip imports and all data paths.
path = Path("artifacts/tc-overnight/t/direction_transfer.py")
module = ast.parse(path.read_text())
constants = {"RHO", "DELTA", "BITS", "SCALE", "METHODS"}
functions = {"sqrt_floor", "sqrt_up", "centers", "separate", "shared", "certify"}
module.body = [node for node in module.body if
               (isinstance(node, ast.Assign) and node.targets[0].id in constants)
               or (isinstance(node, ast.FunctionDef) and node.name in functions)]
code = {"F": F, "isqrt": isqrt}
exec(compile(module, str(path), "exec"), code)
center, sep, shared = (code[k] for k in ("centers", "separate", "shared"))
one, zero = F(1), F(0)
unit = center(one, one, one, zero)
assert center(one, one, F(2), zero) is None and center(zero, one, zero) is None
assert center(one, one, -one, zero)[2:] == (0, [])
assert sep(unit, F(1, 2), zero) and not sep(unit, F(3, 5), zero)
assert sep(center(one, one, rho, zero), zero, zero)
assert shared(unit, zero, zero, F(9, 10), zero)
assert not shared(unit, zero, zero, one, zero)
assert shared(unit, zero, zero, zero, F(1, 3))
assert not shared(unit, zero, zero, zero, F(17, 50))
ratio = center(one, F(4), F(2), zero)
assert ratio[3] == [(F(1, 2), F(2))]
assert shared(ratio, zero, zero, zero, F(2, 5))
assert not shared(ratio, zero, zero, zero, F(401, 1000))
tiny = center(*([F(1, 2**60)]*3))
assert tiny[2:] == (F(1023, 2**30), [(one, F(1854, 2**40))])
assert not sep(tiny, zero, zero) and shared(tiny, zero, zero, F(1, 2**40), zero)
base, pair = ({0, 1, 2, 3}, {0, 4, 5, 6}), ({4, 7, 8, 3}, {1, 7, 9, 6})
for row in range(10):
    lengths = [zero]*10
    lengths[row] = F(9, 10)
    got = code["certify"](unit, base, pair, lengths)
    assert got["separate"] == (row in {3, 6})
    assert got["shared"] == (row in {0, 3, 6, 7})
print("Simple screens, signed row accounting, equality guards and rounding cases passed")
