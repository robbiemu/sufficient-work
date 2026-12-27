"""Rebuild three selected archived panels, including the fits and all signed prices."""
from collections import Counter
from fractions import Fraction as Q
import gzip
from itertools import combinations_with_replacement
import json
from math import ceil
import sys

import numpy as np

from check import E, RHO, SEL, Gram, METHODS, QUERIES, digest, prices, read_receipts, upper
sys.path.insert(0, str(SEL))
import extra_observations as extra

GRID = 2**36
K = 1-RHO**2
IDS = range(64)
PAIRS = tuple(combinations_with_replacement(range(68), 2))
PANELS = ("easy1-text", "hellaswag5-text", "openbook7-text")


def positive(m):
    # Bareiss elimination on exact scaled entries gives the leading principal minors.
    s = max(t.denominator for t in m.flat)
    h = [[t.numerator*(s//t.denominator) for t in row] for row in m]
    prev = 1
    for j,row in enumerate(h):
        pivot = row[j]
        assert pivot > 0
        for i in range(j+1,68):
            for k in range(i,68):
                h[i][k],rem = divmod(pivot*h[i][k]-row[i]*row[k], prev)
                assert not rem
        prev = pivot


def table(data, groups):
    m = np.empty((68,68), dtype=object)
    for n,(i,j) in enumerate(PAIRS):
        value = 0.
        for g in groups:
            value += data[g][n]
        m[i,j] = m[j,i] = Q(value)
    positive(m)
    return m


def order(m,q):
    def rank(i):
        dot = sum(m[i,64:65 if q == "single" else 68])
        return -dot*abs(dot)/m[i,i], i
    return sorted(IDS, key=rank)


def fits(R):
    # Fit all 64 right-hand sides using one exact elimination of the 4 query rows.
    m = np.hstack((R[64:,64:],R[64:,:64]))
    for j in range(4):
        m[j] /= m[j,j]
        for i in range(4):
            if i != j:
                m[i] -= m[i,j]*m[j]
    w = m[:,4:].T
    assert np.array_equal(w @ R[64:,64:], R[:64,64:])
    hi = [upper(R[i,i] - w[i] @ R[i,64:]) for i in IDS]
    return np.array([[Q(round(t*GRID),GRID) for t in row] for row in w]), hi


def moments(m, weights):
    h = weights @ m[:64,:64] @ weights.T
    return h[0,0], h[1,1], h[0,1]


def angle(m, weights):
    # Check the reported enclosure by signed squaring, including negative cosines.
    l,h = extra.angle((m,1),weights)
    x,y,z = moments(m,weights)
    assert min(x,y)>0 and 0 <= h-l <= Q(1,2**100)
    assert l*abs(l)*x*y <= z*abs(z) <= h*abs(h)*x*y
    return l,h


def trial(z,P,R,F,h,W,mu,weights,vis):
    r = Q(z["lam"])
    A = 2-RHO*(r+1/r)
    c,d = weights
    J = A*(np.outer(c,d)+np.outer(d,c)-RHO*(r*np.outer(c,c)+np.outer(d,d)/r))
    B = J + np.diag(K*mu)
    cross = B @ W
    D = np.block([[B,-cross],[-cross.T,W.T @ cross]])
    L = -D
    L[:64,:64] += J
    assert min(D.diagonal()) >= 0
    assert np.array_equal(L[:64,:64],-np.diag(K*mu))
    assert np.array_equal(D,D.T) and np.array_equal(L,L.T)
    X,Y,_ = vis
    aggregate = A*(RHO*(r*X+Y/r)+2*upper(X*Y))
    center = hidden = common = entry = pad = Q()
    u = [upper(P[i,i]) for i in IDS]
    for i,j in PAIRS:
        copies = 1 if i == j else 2
        center += copies*(L[i,j]*F[i,j]+D[i,j]*P[i,j])
        if j >= 64:
            assert D[i,j] == -L[i,j]
            hidden += copies*abs(L[i,j])*upper(R[i,i]*R[j,j])
            common += copies*abs(L[i,j])*(upper(F[i,i]*F[j,j])+upper(P[i,i]*P[j,j]))
        elif i == j:
            hidden += abs(L[i,i])*R[i,i]
            common += abs(L[i,i])*F[i,i]
            aggregate += abs(L[i,i])*P[i,i]
            entry += abs(D[i,i])*P[i,i]
            pad += abs(J[i,i])*(u[i]**2-P[i,i])
        else:
            entry += 2*abs(D[i,j])*u[i]*u[j]
    assert pad > 0 and center <= sum((J*F[:64,:64]).flat)
    assert center == Q(z["center"]) and center-E*hidden == Q(z["source"])
    assert E*common == Q(z["common"])
    ids = [np.flatnonzero(t>0) for t in weights]
    out = prices(h, P.diagonal()[:64], P.diagonal()[64:], *ids, vis, trial=r)
    assert out["state"] == "checked" and out["trial"] == r
    for k,cost in zip(METHODS,(entry+pad,aggregate),strict=True):
        assert E*cost == Q(z[k])
        assert out[k] == center-E*(common+cost)


def panel(tag, prior, archive):
    folder = SEL / "grams"
    path = folder / (tag+".json.gz")
    assert digest(path) == archive["inputs"][tag]
    raw = json.loads(gzip.decompress(path.read_bytes()))
    assert raw["ids"] == list(range(68)) and raw["key"]+"-"+raw["loss"] == tag
    groups = raw["groups"]
    assert len(groups) == 15 and [groups[i] for i in (0,11,13)] == ["head","attn4","attn5"]
    g = raw["grams"]
    whole = table(g,range(15))
    rows,pin = extra.obs.panel(folder, raw["key"], raw["loss"], prior, Counter())
    assert len(rows) == 4 and pin == digest(path)
    for proxy,idx in (("head",[0]),("attention",[0,11,13])):
        P = table(g,idx)
        R = table(g,[i for i in range(15) if i not in idx])
        F = P+R
        assert any(F[i,j] != whole[i,j] for i,j in PAIRS if i == j or j>=64)
        W,hi = fits(R)
        h = Gram(R[:64,64:],R.diagonal()[:64],R[64:,64:],E)
        assert h.ok and hi == h.hi and np.array_equal(W,h.w)
        for q in QUERIES:
            key = f"{tag}-{proxy}-{q}"
            row,old = rows[key],prior[key]
            assert row == archive["rows"][key]
            a,b = order(P,q)[:16], order(F,q)[:16]
            assert a == old["head"] and b == old["full"] and order(F,q) == order(whole,q)
            weights = np.array([[Q(4*(i in ids)-1,4) for i in IDS] for ids in (a,b)])
            vis = moments(P,weights)
            assert vis == tuple(map(Q,row["visible"]))
            angles = [angle(m,weights) for m in (whole,F)]
            ref = Q(old["actual"]["cos"])
            ends = [ref]+[v for pair in angles for v in pair]
            error = max(ends)-min(ends)
            assert error < Q(1,10**10) and all((v>RHO) == row["good"] for v in ends)
            lengths = {i:max(hi[i],Q(1,GRID)) for i in set(a)^set(b)}
            mu = np.array([Q()]*64)
            for i,t in lengths.items():
                mu[i] = Q(ceil(GRID*sum(lengths.values())/t),GRID)
            assert sum(1/m for m in mu if m) <= 1
            for z in row["bounds"]:
                trial(z,P,R,F,h,W,mu,weights,vis)
            print(key, "trials", len(row["bounds"]), f"cos {float(ref):.8f}",
                  f"spread {float(error):.5e}", "pass" if row["entry"] else "abstain")


if __name__ == "__main__":
    prior, archive = read_receipts()
    for name in PANELS:
        panel(name, prior["rows"], archive)
