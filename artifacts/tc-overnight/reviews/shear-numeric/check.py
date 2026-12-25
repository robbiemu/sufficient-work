"""Replay the synthetic shear review from the project root with NumPy and Python 3.11."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random
import sys
from unittest.mock import patch

import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
for line in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
    digest, path = line.split("  ")
    assert sha256(Path(path).read_bytes()).hexdigest() == digest, path
sys.path.insert(0, "artifacts/tc-overnight/shared")
import shear_bound as sb
import shear_rank as sr

print("Pinned inputs match")


def dot(a, b):
    return sum((x*y for x, y in zip(a, b, strict=True)), F(0))


def exact(a):
    return [[F(float(x)) for x in row] for row in a]


def eliminate(a, b, positive=False):
    """Rational Gaussian elimination with a separate RHS and exact determinant."""
    rows = [list(row)+[v] for row, v in zip(a, b, strict=True)]
    det = F(1)
    for i in range(len(rows)):
        j = next(j for j in range(i, len(rows)) if rows[j][i])
        if j != i:
            assert not positive
            rows[i], rows[j] = rows[j], rows[i]
            det = -det
        pivot = rows[i][i]
        assert not positive or pivot > 0
        det *= pivot
        rows[i] = [v/pivot for v in rows[i]]
        for j in range(len(rows)):
            if i != j and rows[j][i]:
                rows[j] = [v-rows[j][i]*w for v, w in zip(rows[j], rows[i])]
    return det, [row[-1] for row in rows]


def mod(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


def check_rank(a, b, h, width, directions):
    """Lift the recorded frame in Q, including the original dependent columns."""
    claim = sr.test(a, b, h, width, directions)
    assert claim["certified"]
    p, frame = claim["prime"], claim["frame"]
    n = a.shape[1]-b.shape[1]-directions
    left, right, ht = exact(a[:, :n]), exact(b[n:].T), exact(h[:, n:])
    keep, piv, free = (frame[key] for key in ("keep", "pivots", "free"))
    retained = [row for i, row in enumerate(right) if any(row) and row not in right[:i]]
    assert retained == [right[i] for i in keep]
    assert free == sorted(set(range(len(ht[0])))-set(piv))
    minor = [[row[i] for i in piv] for row in retained]
    columns = []
    for direction in range(directions):
        vec = [F(0)] * len(ht[0])
        for j, i in enumerate(free, 1):
            vec[i] = F(pow(j, direction, p))
        det, values = eliminate(minor, [-dot(row, vec) for row in retained])
        assert mod(det, p) == frame["det"] != 0
        for i, x in zip(piv, values):
            vec[i] = x
        assert all(dot(row, vec) == 0 for row in right)
        for i in range(n):
            cols = [al[i]*dot(hr, vec) for al, hr in zip(left, ht)]
            columns.append([sum(cols[j:j+width]) for j in range(0, len(cols), width)])
    g = len(a)//width
    matrix = list(zip(*columns[:g]))
    det, _ = eliminate(matrix, [F(0)]*g)
    assert mod(det, p) == claim["response"]["det"] != 0
    data = b"".join(mod(x, p).to_bytes(2, "little") for row in matrix for x in row)
    assert sha256(data).hexdigest() == claim["response"]["residue_sha256"]
    return claim


def remove(row, basis):
    for vec in basis:
        ratio = dot(row, vec)/dot(vec, vec)
        row = [x-ratio*v for x, v in zip(row, vec)]
    return row


def reference(a, b, u, v, width):
    """Use exact Gram-Schmidt, explicit coefficient arrays and squared distances."""
    n = (a.shape[1]-b.shape[1])//2
    basis = []
    for col in exact(b[n:].T):
        vec = remove(col, basis)
        if any(vec):
            basis.append(vec)
    aa, uu, vv = map(exact, (a, u, v))
    rows, targets = [], []
    for i in range(0, len(a), width):
        normal = [F(0)]*(n*(a.shape[1]-n))
        target = F(0)
        for j in range(i, i+width):
            h = [y-x for x, y in zip(uu[j], vv[j])]
            projected = remove(h[n:], basis)
            outer = [x*y for x in aa[j][:n] for y in projected]
            normal = [x+y for x, y in zip(normal, outer)]
            target += sum((x-z)**2-(x-y)**2 for x, y, z in zip(aa[j], uu[j], vv[j]))/2
        rows.append(normal)
        targets.append(target)
    return rows, targets, basis


def compare(a, b, u, v, width, masks=True, diagnostic=True):
    rows, target, basis = reference(a, b, u, v, width)
    meta, blocks = sb.inputs(a, b, u, v)
    n = meta["left"]
    err = meta["projection"]["error"]
    if basis:
        _, q = sb.projector(b[n:])
        q = exact(q)
        gap = [[dot(x, y)-sum(w[i]*w[j]/dot(w, w) for w in basis)
                for j, y in enumerate(q)] for i, x in enumerate(q)]
        for sign in (-1, 1):
            eliminate([[F(err)*(i == j)+sign*x for j, x in enumerate(row)]
                       for i, row in enumerate(gap)], [F(0)]*len(q), True)
    else:
        assert err == 0
    k0, d0, scale, info = sb.normalized(blocks, a, u, v, width, err)
    out = sb.evaluate(blocks, a, b, u, v, width, err, mask=1 if diagnostic else None)
    assert out["certified"] and "unknown" not in out
    _, proposal = sb.certify(k0, d0, info["gram_gap"], info["target_gap"])
    x = list(map(F, proposal))
    g = len(rows)
    raw = [[dot(x, y) for y in rows] for x in rows]
    _, center = eliminate(raw, target, True)
    r2 = dot(target, center)
    rows = [[x/F(s) for x in row] for row, s in zip(rows, scale)]
    k = [[dot(x, y) for y in rows] for x in rows]
    d = [v/F(s) for v, s in zip(target, scale)]
    assert sum((k[i][j]-F(k0[i, j]))**2 for i in range(g) for j in range(g)) <= F(out["gram_gap"])**2
    assert sum((di-F(q))**2 for di, q in zip(d, d0)) <= F(out["target_gap"])**2
    floor = F(out["eigen_lower"])
    eliminate([[x-floor*(i == j) for j, x in enumerate(row)] for i, row in enumerate(k)],
              [F(0)]*g, True)
    assert sum((di-dot(row, x))**2 for di, row in zip(d, k)) <= F(out["inverse_residual"])**2
    assert F(out["squared_lower"]) <= r2 <= F(out["squared_upper"])
    assert F(out["lower"])**2 <= r2 <= F(out["upper"])**2
    assert all(F(r)**2 > r2 for r in out["yes"])
    assert all(F(r)**2 <= r2 for r in out["no"])
    if masks:
        eps, cap = (F(out["witness"][key]) for key in ("epsilon", "cap"))
        assert eps > 0 and eps**2*g < (cap-F(out["upper"]))**2*floor
        cols = exact(b[n:].T)
        aa, uu, vv = map(exact, (a, u, v))
        for signs in product((-1, 1), repeat=g):
            _, multipliers = eliminate(k, [di+eps*t for di, t in zip(d, signs)], True)
            f = [dot(multipliers, column) for column in zip(*rows)]
            assert dot(f, f) < cap**2
            ell = b.shape[0]-n
            assert all(dot(f[j:j+ell], col) == 0 for col in cols for j in range(0, len(f), ell))
            assert all(dot(row, f)-di == eps*t for row, di, t in zip(rows, d, signs))
            gaps = [F(0)]*g
            for r, row in enumerate(aa):
                moved = row[:n]+[row[n+i]+dot(row[:n], f[i::ell]) for i in range(ell)]
                gaps[r//width] += sum((x-y)**2-(x-z)**2 for x, y, z in zip(moved, uu[r], vv[r]))/2
            assert gaps == [eps*t*F(s) for s, t in zip(scale, signs)]
    return r2, out

# Exact residue conversion, including the finite endpoints of binary64.
tiny = np.nextafter(0., 1.)
vals = np.array([0., -0., tiny, -tiny, 2.**-133, -2.**-24, 1.5, np.finfo(float).max])
for p in sr.PRIMES:
    assert sr.residues(vals, p).tolist() == [mod(F(v), p) for v in vals]
    # J+I has determinant m+1. A swap changes the sign. Cross a 256-row chunk.
    mat = np.eye(282, dtype=np.int64)+1
    mat[[0, 1]] = mat[[1, 0]]
    cert = sr.minor(mat, p, lambda: None, block=25)
    assert cert["det"] == (-283) % p
swap = np.eye(25, dtype=np.int64)
swap[[0, -1]] = swap[[-1, 0]]
assert sr.minor(swap, sr.PRIMES[0], lambda: None) is None
print("Exact dyadic residues and recursive block determinants pass for three primes")
print("Invertible permutation with singular leading block produces unknown")

a = np.zeros((2, 67))
a[:, :2] = [[256, 3], [5, 256]]
b = np.zeros((67, 64))
v = np.zeros_like(a)
v[:, -1] = 1
claim = check_rank(a, b, v, 1, 1)
assert claim["failed"] == [[65521, "response pivot"]] and claim["prime"] == 65519
b[2:4, :2] = a[:, :2].T
a[:, :2] = np.eye(2)
claim = check_rank(a, b, v, 1, 1)
assert claim["failed"] == [[65521, "activation minor"]] and claim["prime"] == 65519
assert not sr.test(a[1:], np.zeros_like(b), v[1:], 1, 1)["certified"]
print("Activation and response each fall back to 65519. A missed independent column gives unknown")

rng = Random(41)


def integers(m, k):
    return np.array([[float(rng.randint(-6, 6)) for _ in range(k)] for _ in range(m)])


a, u, v = integers(6, 8)/4, integers(6, 8), integers(6, 8)/2
b = integers(8, 4)
b[:, 2] = b[:, 0]
b[4, (0, 2)] = [0., -0.]
b[:, 3] = 0.
s = sr.minimum(4, 8, 4)
assert s == 2
check_rank(a[:4], b, (v-u)[:4], 1, s)
check_rank(a, b, v-u, 2, 1)
wide = np.zeros((36, 76))
words = np.zeros_like(wide)
for i in range(36):
    wide[i, i % 6] = 1
    words[i, 6+15+i//6] = 1
assert sr.minimum(36, 76, 64) == 6
check_rank(wide, np.zeros((76, 64)), words, 1, 6)
print("Exact lifted frames, response determinants and byte hashes match for rows and groups")
for width in (1, 2, 3):
    r2, out = compare(a, b, u, v, width)
    assert out["witness"]["wrong"] == 0
    print(f"width {width}, R^2 = {r2}, {2**(6//width)} exact lifts checked")

# Reconstruct the two-row regression with a trailing zero to keep a two-column left
# block under the regular split. Round scales in rational units for these two rows.
a = np.array([[8., 1, 1, -1, 0], [16., 4, 4, -4, 0]])
b = np.array([[127., 0, 1, 1, 0]]).T
words = []
for divisor in (7, 8):
    word = []
    for row, denom in zip(exact(a), (1024, 512)):
        scale = F(round(max(row)*denom/divisor), denom)
        word.append([float(max(-7, min(7, round(x/scale)))*scale) for x in row])
    words.append(np.array(word))
r2, out = compare(a, b, *words, 1)
assert r2 == F(1154959353, 536870912) and 1 in out["no"] and 2 in out["yes"]
print(f"Two-row nearest-word example, R^2 = {r2}, four exact lifts checked")

# Boundary masks at a positive radius, zero center, zero normals and tile cancellation.
b = np.zeros((66, 64))
b[0] = 1
a = np.eye(66)[0:1]
v = 2*a+np.eye(66)[1:2]
for left, right in ((a, v), (v, a)):
    r2, out = compare(a, b, left, right, 1)
    assert r2 == 1 and 1 not in out["yes"]+out["no"]
    assert .5 in out["no"] and 2 in out["yes"]
tile = [np.repeat(x, 64, axis=0) for x in (a, v)]
check_rank(tile[0], b, tile[1]-tile[0], 64, 1)
assert compare(tile[0], b, tile[0], tile[1], 64)[0] == 1
v = np.eye(66)[1:2]
for size in (1., 2.**60):
    r2, out = compare(size*a, b, -v, v, 1)
    w = out["witness"]
    assert r2 == 0 and out["yes"] == list(sb.RADII)
    assert w["wrong"] == int(size > 1) and w["factored_wrong"] == 0
    assert w["factored_min"] > 0 and w["measured_norm"] < w["cap"]
    if size > 1:
        assert w["min_scaled_margin"] == 0 and w["factored_min"] == w["epsilon"]
print("R*=1 stays unresolved at equality in either word order. Width 64 agrees")
print("R*=0 at A=2^60 e1. Direct diagnostic ties, factored sign and exact lifts pass")
meta, blocks = sb.inputs(a, b, -v, v)
for proposal in (np.array([np.nan]), np.array([2.**71]), np.linalg.LinAlgError("test")):
    with patch.object(np.linalg, "solve", side_effect=[np.zeros(1), proposal]):
        out = sb.evaluate(blocks, a, b, -v, v, 1, meta["projection"]["error"], mask=1)
        assert out["certified"] and "witness" not in out and "unknown" not in out
        assert "witness_unknown" in out and out["yes"] == list(sb.RADII)
print("Nonfinite, oversized and failed witness solves leave the proved radius separate")


def unknown(a, b, u, v, width):
    try:
        meta, blocks = sb.inputs(a, b, u, v)
    except (np.linalg.LinAlgError, ValueError):
        return
    out = sb.evaluate(blocks, a, b, u, v, width, meta["projection"]["error"])
    assert "unknown" in out and not out["certified"]


unknown(a, b, a, a, 1)
unknown(a, b, a, 2*a, 1)
for width in (1, 2):
    opposite = np.vstack((v, -v))
    unknown(np.vstack((a, a)), b, -opposite, opposite, width)
dependent = b.copy()
dependent[1, :2] = [1, 2]
assert not sr.test(a, dependent, v, 1, 1)["certified"]
unknown(a, dependent, -v, v, 1)
r2, out = compare(a*2.**-37, b, -v*2.**-24, v*2.**-24, 1)
assert r2 == 0 and out["min_scale"] == 2.**-60
unknown(a*2.**-38, b, -v*2.**-24, v*2.**-24, 1)
print("Identical words, zero or dependent normals, and dependent distinct inputs stay unknown")
print("Diagonal 2^-120 accepted, 2^-122 refused")

# A tilted QR proposal, inaccurate inverse, and inaccurate solves must be charged.
a = np.array([[1., 0., 0.]])
b = a[:, ::-1].T.copy()
v = np.array([[0., 2., 1.]])
u = v*0
q = np.array([[1/256], [63/64]])
with patch.object(np.linalg, "qr", return_value=(q, np.eye(1))), \
     patch.object(np.linalg, "inv", return_value=np.array([[63/64]])):
    r2, out = compare(a, b, u, v, 1)
    assert r2 == F(25, 16) and out["gram_gap"] > .01
with patch.object(np.linalg, "inv", return_value=np.zeros((1, 1))):
    unknown(a, b, u, v, 1)
for value in (-1., tiny, 1.):
    with patch.object(np.linalg, "solve", return_value=np.array([value])):
        r2, out = compare(a, b, u, v, 1, False, False)
        assert r2 == F(25, 16)
for routine, answer in (("cholesky", np.zeros((1, 1))), ("solve", np.array([np.inf]))):
    with patch.object(np.linalg, routine, return_value=answer):
        unknown(a, b, u, v, 1)
print("Tilted projection and three inaccurate solutions enclose 25/16. Invalid proposals refused")

# All 256 single-coordinate normals in a 16 by 16 rectangle are orthonormal.
a = np.zeros((256, 96))
b = np.zeros((96, 64))
u = np.zeros_like(a)
v = np.zeros_like(a)
for j in range(len(a)):
    a[j, j//16] = 1
    v[j, 16+j%16] = 1
meta, blocks = sb.inputs(a, b, u, v)
for width in (1, 64):
    out = sb.evaluate(blocks, a, b, u, v, width, meta["projection"]["error"], mask=1)
    assert out["certified"] and out["lower"] < 8 < out["upper"]
    assert out["no"] == [.25, .5, 1., 2., 4.] and out["yes"] == [16.]
    assert out["witness"]["wrong"] == out["witness"]["factored_wrong"] == 0
print("256 row and four tile normals both give R*=8. Cap 8 remains unresolved")
