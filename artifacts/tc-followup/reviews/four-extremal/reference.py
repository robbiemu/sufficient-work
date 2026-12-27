"""Rebuild score keys and certify the measured full Gram by integer minors."""
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

from completion import box, coeff, dot, moments

X = Path(__file__).resolve().parents[2]
OLD = X.parent/"tc-overnight/t"


def read(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw), sha256(raw).hexdigest()


def archive(rec):
    i = rec["idx"]
    panel, a = read(OLD/f"panels/final-{i:02}.json")
    four, b = read(OLD/f"four/four-{i:02}.json")
    assert a == rec["source"] == four["canonical"] and b == rec["four"]
    assert panel["idx"] == four["idx"] == i
    assert panel["subject"] == four["subject"] == rec["subject"]
    for mode, table in zip(("head", "full"), rec["tables"], strict=True):
        n = [row[0] for row in panel[mode]["rows"]]
        d = [row[1:] for row in four["dots"][mode]]
        assert n == rec["n"][mode] and d == rec["d"][mode]
        assert four["query_grams"][mode]["four"] == rec["H"][mode]
        values = [[F(x/sqrt(u)) for x in row] for u, row in zip(n, d, strict=True)]
        scale = max(x.denominator for row in values for x in row)
        assert [[x*scale for x in row] for row in values] == table


def positive(m):
    """Bareiss elimination on the distinct rows and their matching columns."""
    keep = {}
    for i, row in enumerate(m):
        keep.setdefault(tuple(row), i)
    a = [[row[j] for j in keep.values()] for row in keep]
    n = len(a)
    last = 1
    for k in range(n):
        p = a[k][k]
        assert p > 0
        for i in range(k+1, n):
            for j in range(i, n):
                a[i][j], r = divmod(p*a[i][j]-a[k][i]*a[k][j], last)
                assert r == 0
        last = p
    return n


def measured(rec, pin):
    i = rec["idx"]
    data, digest = read(X/f"selection/qwen/final-{i:02}.json.gz")
    assert digest == pin
    plan, plan_digest = read(X/"plans/qwen-pins.json")
    assert data["code"]["qwen-pins.json"] == plan_digest
    assert data["ids"] == plan["training"][i] and data["validation"] == plan["four"][i]
    assert data["idx"] == i and data["subject"] == rec["subject"]
    assert data["groups"] == ["readout", "input", "cross", "small"]+[
        label+str(k) for k in range(24) for label in ("attention", "mlp")]
    assert len(data["grams"]) == 52
    packed = [0.0]*2346
    for row in data["grams"]:
        packed = [x+y for x, y in zip(packed, row, strict=True)]
    scale = max(x.as_integer_ratio()[1] for x in packed)
    m = [[0]*68 for _ in range(68)]
    entries = iter(packed)
    for j in range(68):
        for k in range(j, 68):
            m[j][k] = m[k][j] = int(F(next(entries))*scale)
    rank = positive(m)
    nn = [F(m[j][j], scale) for j in range(64)]
    dots = [[F(x, scale) for x in row[64:]] for row in m]
    gap = box(*moments(rec), nn, dots[:64], dots[64:])

    @lru_cache(maxsize=None)
    def update(mask):
        c = coeff(mask)
        v = [dot(row[:64], c) for row in m[:64]]
        return c, v, dot(c, v)

    @lru_cache(maxsize=None)
    def check(pair):
        a, _, x = update(pair[0])
        _, b, y = update(pair[1])
        z = dot(a, b)
        assert x > 0 and y > 0 and z*z <= x*y
        return z >= 0 and 25*z*z >= 16*x*y, z/sqrt(x*y)
    return check, scale, rank, gap
