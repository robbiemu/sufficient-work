"""Independent synthetic tests of two uncertainty budgets and a strict guard."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import ceil, inf, nextafter
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "selection"))
import check_observations as obs
import paid
import checked_screen as safe
import uncertain
from certify import certify

assert __debug__
e, rho, K = Q(1, 1024), Q(4, 5), Q(9, 25)
a, b = range(16), range(1, 17)


def bank(n=0):
    r = [0]*64
    r[0] = r[16] = n
    return safe.Gram([[0]*4]*64, r, np.eye(4), e)


def guards():
    h = bank()
    count = 0
    for trial in (nextafter(.5, 1.), Q(1, 2)+Q(2)**-100, 1., 2-Q(2)**-100, nextafter(2., 1.)):
        r = Q(trial)
        limit = rho*r
        for value in (nextafter(float(limit), 0), limit, nextafter(float(limit), inf),
                      limit-Q(2)**-16000, limit+Q(2)**-16000):
            expected = 2*(2-rho*(r+1/r))*(Q(value)-limit)
            answer = certify(h, a, b, (1., r*r, value), trials=[trial])
            if expected > 0:
                assert answer == dict(answer="guaranteed", trial=r, lower=expected)
                assert type(answer["trial"]) is type(answer["lower"]) is Q
            else:
                assert answer["answer"] == "unknown"
            count += 1
    for bad in (.5, 2, nextafter(.5, 0.), nextafter(2., inf)):
        try:
            certify(h, a, b, (1, 1, 1), trials=[bad])
        except ValueError:
            continue
        raise AssertionError("accepted invalid scalar")
    print("strict guard", count, "exact comparisons and four invalid scalar rejections")


def boundaries():
    for threshold in (Q(1023, 1025), Q(1015, 1025)):
        for n in (nextafter(float(threshold), 0), threshold, nextafter(float(threshold), 2)):
            out = uncertain.combined(bank(n), [0, 16]+[0]*62, [0]*4, a, b, [9.]*3)
            assert len(out["bounds"]) == 1
            line = out["bounds"][0]
            for name, factor in (("entry", 1), ("aggregate", 9)):
                expected = Q(36, 25)*(1-Q(n)-e*(Q(n)+factor))
                assert Q(line["center"])-Q(line["common"])-Q(line[name]) == expected
                assert out[name] == (expected > 0)
    # Common rows 2 and 3 carry opposite visible values.
    result = uncertain.combined(bank(), [0, 16, 4096, 4096]+[0]*60, [0]*4, a, b, [9]*3)
    assert result["aggregate"] and not result["entry"]
    print("two exact joint thresholds, four binary64 neighbors and reversed order under cancellation")


def upper(x):
    # Minimal dyadic upper root on the specified grid.
    s = 1 << (40+max(0, (x.denominator.bit_length()-x.numerator.bit_length()+1)//2))
    y = uncertain.up(x)
    assert (s*y).denominator == 1 and y*y >= x and (y == 0 or (y-Q(1, s))**2 < x)
    return y


def prices(row, first, second, visible, other):
    P, R = [[[Q(float(t)) for t in line] for line in table] for table in (visible, other)]
    f = [P[i][i]+R[i][i] for i in range(68)]
    p = [P[i][i] for i in range(68)]
    h = safe.Gram(*paid.args(other), e)
    assert h.ok
    c, d = [[Q(i in ids)-Q(1, 4) for i in range(64)] for ids in (first, second)]
    z = [x-y for x, y in zip(c, d)]
    lengths = {i:max(h.hi[i], Q(1, 2**36)) for i in range(64) if z[i]}
    mu = {i:Q(ceil(2**36*sum(lengths.values())/x), 2**36) for i, x in lengths.items()}
    assert sum(1/x for x in mu.values()) <= 1
    def moment(x, y):
        return sum(x[i]*y[j]*P[i][j] for i in range(64) for j in range(64))
    X, Y, Z = moment(c, c), moment(d, d), moment(c, d)
    assert (X, Y, Z) == tuple(map(Q, row["visible"]))
    def lift(x):
        return x+[-sum(x[i]*h.w[i][j] for i in range(64)) for j in range(4)]
    passes = dict(entry=False, aggregate=False)
    for rec in row["bounds"]:
        r = Q(rec["lam"])
        A = 2-rho*(r+1/r)
        v = lift([(1-rho*r)*x+(1-rho/r)*y for x, y in zip(c, d)])
        q = lift(z)
        D = {(i,j):v[i]*v[j]-K*q[i]*q[j]
             for i,j in combinations_with_replacement(range(68), 2)}
        for k,m in mu.items():
            residual = {k:Q(1), **{64+j:-t for j,t in enumerate(h.w[k])}}
            for i,j in combinations_with_replacement(residual, 2):
                D[i,j] += K*m*residual[i]*residual[j]
        center = common = entry = old = pad = Q()
        aggregate = A*(rho*r*X+rho*Y/r+2*upper(X*Y))
        for (i,j), coeff in D.items():
            mult = 1 if i == j else 2
            J = A*(c[i]*d[j]+d[i]*c[j]-rho*(r*c[i]*c[j]+d[i]*d[j]/r)) if j < 64 else Q()
            L = J-coeff
            center += mult*(J*P[i][j]+L*R[i][j])
            if j >= 64:
                common += mult*(abs(L)*upper(f[i]*f[j])+abs(coeff)*upper(p[i]*p[j]))
                old += mult*abs(L)*upper(R[i][i]*R[j][j])
            elif i == j:
                common += abs(L)*f[i]
                old += abs(L)*R[i][i]
                entry += abs(coeff)*p[i]
                pad += abs(J)*(upper(p[i])**2-p[i])
                aggregate += abs(L)*p[i]
            else:
                assert L == 0
                entry += mult*abs(coeff)*upper(p[i])*upper(p[j])
        assert pad > 0
        assert Q(rec["center"]) == center and Q(rec["common"]) == e*common
        assert Q(rec["source"]) == center-e*old
        for name, price in (("entry", entry+pad), ("aggregate", aggregate)):
            assert Q(rec[name]) == e*price
            passes[name] |= center > e*(common+price)
    assert all(row[k] == flag for k,flag in passes.items())
    return len(row["bounds"])


def panel():
    g = np.repeat(np.eye(68)[None], 15, axis=0)
    for i in range(64):
        g[0,i,i], g[1,i,i] = 1+i%3, 2+i%7
        for j in range(4):
            x = ((64-i)*(j+1)+512*(i < 16))/2**14
            y = ((i == 16)-(i == 0)+((i == 17)-(i == 1))*(j > 0))/4
            z = ((i == 18)-(i == 2))/8
            for layer, value in ((0,x), (1,y), (11,z)):
                g[layer,i,64+j] = g[layer,64+j,i] = value
    g[0,60,60] = 1.1
    g[1,64:,64:] += 1/16
    g[0,64:,64:] += 1/8
    g[11,6,6] = 400
    g[11,6,64:] = g[11,64:,6] = 1
    reference = paid.batch(g, Counter())
    prior = {"demo2-test-"+k:v for k,v in reference.items()}
    i,j = np.triu_indices(68)
    fixture = dict(key="demo2", loss="test", groups=paid.p.GROUPS, ids=list(range(68)),
                   grams=g[:,i,j].tolist())
    with TemporaryDirectory(dir=HERE) as tmp:
        path = Path(tmp)/"demo2-test.json.gz"
        path.write_bytes(gzip.compress(json.dumps(fixture).encode(), mtime=0))
        rows, _ = obs.panel(path.parent, "demo2", "test", prior, Counter())
    count = 0
    for label,row in rows.items():
        idx = [0,11,13] if "attention" in label else [0]
        parts = g[idx].sum(0), g[[i for i in range(15) if i not in idx]].sum(0)
        assert sum(Q(float(x[60,60])) for x in parts) != Q(float(g.sum(0)[60,60]))
        old = prior[label]
        count += prices(row, old["head"], old["full"], *parts)
    assert len(rows) == 4 and all(0 < sum(r[k] for r in rows.values()) < 4 for k in ("entry","aggregate"))
    print("synthetic panel", len(rows), "requests", count, "trials with all 2346 symmetric prices checked")


if __name__ == "__main__":
    guards()
    boundaries()
    panel()
