"""Exact small witnesses and public certificate accounting. Run at project root."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import isqrt, prod
from pathlib import Path
from random import Random


ROOT = Path("artifacts/tc-overnight/shared")
RECEIPTS = ROOT / "shears"
PRIMES = (65521, 65519, 65497)


def least(g, k, b):
    delta = k*k - 4*g
    if delta >= 0:
        s = (k - isqrt(delta) + 1)//2
        if s <= k-b:
            return s
    return None


def transpose(a):
    return list(zip(*a, strict=True))


def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def mul(a, b):
    cols = transpose(b)
    return [[dot(v, w) for w in cols] for v in a]


def zero(a):
    return not any(any(row) for row in a)


def solve(a, rhs):
    """Rational determinant and one solution by elimination and substitution."""
    n = len(a)
    z = [list(map(Q, row)) + [Q(t)] for row, t in zip(a, rhs, strict=True)]
    det = Q(1)
    for i in range(n):
        j = next(j for j in range(i, n) if z[j][i])
        if j != i:
            z[i], z[j] = z[j], z[i]
            det = -det
        det *= z[i][i]
        for j in range(i+1, n):
            ratio = z[j][i]/z[i][i]
            for t in range(i, n+1):
                z[j][t] -= ratio*z[i][t]
    x = [Q(0)]*n
    for i in reversed(range(n)):
        x[i] = (z[i][-1]-dot(z[i][:-1], x))/z[i][i]
    assert [dot(row, x) for row in a] == rhs
    return det, x


def parameter(normals, pivots, initial):
    """Extend prescribed coordinates to an exact vector in a null space."""
    x = initial[:]
    assert all(x[i] == 0 for i in pivots)
    small = [[row[i] for i in pivots] for row in normals]
    _, answer = solve(small, [-dot(row, x) for row in normals])
    for i, y in zip(pivots, answer, strict=True):
        x[i] = y
    assert all(dot(row, x) == 0 for row in normals)
    return x


def sample(k, m, restricted):
    """Two independent B columns, with extra copies and zeros at width 14."""
    rng = Random(169*k + m)
    def matrix():
        return [[Q(rng.randint(-12, 12), 8) for _ in range(k)] for _ in range(m)]
    a, h = matrix(), matrix()
    # The first two independent row indices are 1 and 3 in each support.
    rows = [(0, 0), (3, 6), (1, 2), (2, 9), (-1, 2), (2, -4), (5, 1), (0, 7)]
    b = [[Q(x, 2), Q(y, 4)] for x, y in (rows*2)[:k]]
    if k == 14:
        b = [[x, y, x, 0] for x, y in b]
    s = least(m, k, 2)
    assert s == 2
    start = k-len(b[0])-s if restricted else 0
    piv = [start+1, start+3]
    free = [i for i in range(start, k) if i not in piv]
    v = []
    for power in (1, 2):
        r = [0]*k
        for j, i in enumerate(free, 1):
            r[i] = j**power
        v.append(parameter(transpose(b)[:2], piv, r))
    assert zero(mul(v, b))
    left = []
    for i in range(start or k):
        if i not in free[:s]:
            r = [int(i == j) for j in range(k)]
            left.append(parameter(v, free[:s], r))
    assert zero(mul(v, transpose(left)))
    # Build actual k by k changes, with the left index varying fastest.
    basis = [[[x*y for y in w] for x in u] for w in v for u in left][:m]
    assert len(basis) == m
    effects = []
    for z in basis:
        assert zero(mul(z, z)) and zero(mul(z, b))
        effects.append([dot(row, delta) for row, delta in zip(mul(a, z), h, strict=True)])
    response = transpose(effects)
    det, _ = solve(response, [0]*m)
    return a, b, h, basis, response, det


def reduce_q(q, prime):
    return q.numerator*pow(q.denominator, -1, prime) % prime


CASES = ((4, 4, False), (14, 15, False), (14, 15, True))


def examples():
    for k, m, restricted in CASES:
        a, b, h, basis, response, det = sample(k, m, restricted)
        residues = [reduce_q(det, p) for p in PRIMES]
        assert all(residues)
        print("rational example", k, m, "suffix" if restricted else "dense", residues)
        if k != 4:
            continue
        # Candidate zero is A. Candidate one is A + H.
        half = [dot(row, row)/2 for row in h]
        for signs in product((-1, 1), repeat=m):
            _, coeff = solve(response, [d+t for d, t in zip(half, signs, strict=True)])
            z = [[dot(coeff, [e[i][j] for e in basis]) for j in range(k)] for i in range(k)]
            assert zero(mul(z, z)) and zero(mul(z, b))
            for dz, word, t in zip(mul(a, z), h, signs, strict=True):
                error = [x-y for x, y in zip(dz, word, strict=True)]
                assert dot(dz, dz) - dot(error, error) == 2*t
        print("strict masks at the sharp cap", 2**m)
    assert least(2, 2, 0) is None
    for a, b in product((Q(-2), Q(3)), (Q(-4), Q(5))):
        z = [[a, -a*a/b], [b, -a]]
        assert zero(mul(z, z)) and z[0][0]*z[1][1] == z[0][1]*z[1][0]
        # Midpoint at A, difference e1. Subtract the squared distances.
        assert [(x+Q(1, 2))**2 - (x-Q(1, 2))**2 for x, y in z] == [2*a, 2*b]
    print("strict masks in the nonlinear union", 4)
    # The width-three example has two independent row comparisons.
    assert least(2, 3, 1) == 1
    for a, b in product((-1, 1), repeat=2):
        z = [[0, 0, a], [0, 0, b], [0, 0, 0]]
        assert zero(mul(z, z)) and mul(z, [[1], [0], [0]]) == [[0], [0], [0]]
        assert mul(z, [[0], [0], [1]])[:2] == [[a], [b]]
    count = 0
    for k in range(1, 14):
        for b in range(k+1):
            for g in range(1, k*k//4+2):
                valid = [s for s in range(1, k+1) if 2*s <= k and b+s <= k and g <= s*(k-s)]
                assert least(g, k, b) == (valid[0] if valid else None)
                count += 1
    print("dimension thresholds", count)
    assert 8192*max(PRIMES)**2 + max(PRIMES) < 2**46
    assert 2*7*65504*2**24 < 2**44
    assert all(p % j for p in PRIMES for j in range(2, isqrt(p)+1))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((RECEIPTS / name).read_bytes())


def result(cert, g, k, s, wider=False):
    """Check the public metadata and block products, without private arrays."""
    n = (g+s-1)//s if wider else k-64-s
    assert cert["left"] == n and cert["right"] == k-n and n*s >= g
    assert cert["rank" if wider else "s"] == s
    failed = cert["failures" if wider else "failed"]
    assert tuple(p for p, _ in failed) == PRIMES[:len(failed)]
    assert all(reason in ("activation minor", "response pivot") for _, reason in failed)
    if not cert["certified"]:
        assert len(failed) == len(PRIMES)
        return False
    p, frame, resp = cert["prime"], cert["frame"], cert["response"]
    assert p == PRIMES[len(failed)] and 0 < frame["det"] < p
    assert frame["keep"] == sorted(set(frame["keep"]) & set(range(64)))
    assert len(frame["keep"]) == len(frame["pivots"])
    assert frame["pivots"] == sorted(set(frame["pivots"]) & set(range(k-n)))
    assert frame["free"] == sorted(set(range(k-n))-set(frame["pivots"]))
    assert len(frame["free"]) >= s
    assert resp["block"] == 384 and len(resp["pivots"]) == (g+383)//384
    assert all(0 < x < p for x in resp["pivots"])
    assert prod(resp["pivots"]) % p == resp["det"] != 0
    assert len(bytes.fromhex(resp["residue_sha256"])) == 32
    return True


def account():
    dims = {"q_proj": (896, 896), "k_proj": (128, 896), "v_proj": (128, 896),
            "o_proj": (896, 896), "gate_proj": (4864, 896),
            "up_proj": (4864, 896), "down_proj": (896, 4864)}
    layers = [0, 12] + [i for i in range(24) if i not in (0, 12)]
    deficiency = read("deficiency.json")
    obstruction = read("obstruction.json")
    assert obstruction["previous"] == digest(RECEIPTS / "deficiency.json")
    assert deficiency["checked"] == {"thin": 168, "tile": 168}
    assert obstruction["checked"] == 168
    for name, stage in (("deficiency", deficiency), ("obstruction", obstruction)):
        assert stage["code"] == digest(ROOT / (name+".py"))
        assert stage["sources"] == deficiency["sources"]
        assert stage["activation"] == deficiency["activation"]
    for name in ("capture_shared", "measure_shared", "measure_shear", "shear_rank", "dyadic"):
        assert deficiency["sources"][name+".py"] == digest(ROOT / (name+".py"))
    recovered = {r["source"]: r for r in deficiency["results"]}
    wider = {r["pos"]: r for r in obstruction["results"]}
    assert len(recovered) == len(deficiency["results"]) and len(wider) == len(obstruction["results"])
    selected, suffix, dense = {}, [], []
    for phase, width in (("tile", 64), ("thin", 1)):
        ranks, reached, failed = Counter(), Counter(), []
        for i, (layer, name) in enumerate(product(layers, dims)):
            file = f"shear-{phase}-{i:03d}.json"
            rec = read(file)
            assert (rec["phase"], rec["pos"], rec["layer"], rec["name"]) == (phase, i, layer, name)
            assert rec["run"]["sources"] == deficiency["sources"]
            assert rec["run"]["activation"] == deficiency["activation"] and rec["run"]["threads"] == 1
            m, k = dims[name]
            assert rec["codes_checked"] == 2*((m+127)//128)
            identity = (rec["tensor"], rec["bank"], rec["table"])
            assert selected.setdefault(i, identity) == identity
            g = m//width
            s = least(g, k, 64)
            assert s == least(g, k, 0)
            ranks[s] += 1
            cert = rec["sparse"]
            assert (cert["g"], cert["width"]) == (g, width)
            if result(cert, g, k, s):
                reached["original"] += 1
                continue
            failed.append(i)
            if all(why == "activation minor" for _, why in cert["failed"]):
                repair = recovered.pop(file)
                assert repair["pos"] == i and repair["parent"] == digest(RECEIPTS / file)
                sub = repair["sparse"]
                assert sub["frame"]["keep"] == repair["frame"]["basis"]
                assert (sub["g"], sub["width"]) == (g, width)
                assert result(sub, g, k, s)
                reached["span"] += 1
                continue
            assert phase == "thin"
            item = wider.pop(i)
            assert item["source"] == file and item["parent"] == digest(RECEIPTS / file)
            fixed = item["fixed"]
            assert fixed["blocked"] == sorted(set(fixed["zero_left"]+fixed["zero_delta"]+fixed["in_span"]))
            passed = result(item["wider"], g, k, s, wider=True)
            if not fixed["blocked"]:
                assert passed
                suffix.append(i)
            if passed:
                reached["wider"] += 1
            else:
                reached["pending"] += 1
                dense.append(i)
        assert failed == deficiency["failures"][phase]
        print(phase, "least rank counts", sorted(ranks.items()), "prior stages", dict(reached))
    assert not recovered and not wider
    assert suffix == [0, 1] and dense == [39, 47, 53, 54, 88, 89, 145]
    print("old suffix retest", suffix)
    print("dense frame candidates", dense)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    examples()
    account()
