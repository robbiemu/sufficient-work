"""Independent three-class checks and direct decimal comparisons for the T2 oracle."""
from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

import numpy as np

import audit_tc_t2_extrema as ext
import audit_tc_t2_pooled as cold
import replay_tc_t2_certified as dense
import replay_tc_t2_means as means


if not __debug__:
    raise RuntimeError("enable assertions")


def rational():
    # All candidate masses are positive, so they are exponentials of finite logits.
    # Scale each coefficient by 8*Q to compute every full decision in integers.
    count, limits, decisions = Counter(), [], []
    large = 1 << 20
    for raw, t in product(((1, 1, 1), (3, 2, 1), (1, 1, 4)), range(3)):
        Q, R = sum(raw), list(raw)
        R[t] -= Q
        r = np.array(R) / Q
        lower, upper = np.nextafter(r, -np.inf), np.nextafter(r, np.inf)
        yy = np.tile(np.arange(3), 3)
        hh = np.repeat([-1., 0., 1.], 3)
        for level in (-6, -2, 0, 2, 5):
            neg, pos = cold.signs(lower, upper, yy, np.nextafter(hh, -np.inf),
                                  np.nextafter(hh, np.inf), level/8)
            for i, (y, h) in enumerate(zip(yy.tolist(), hh.astype(int).tolist(), strict=True)):
                b = [8*h*(v-R[y]) - level*Q for v in R]
                assert all((not neg[i,j] or u < 0) and (not pos[i,j] or u > 0) for j,u in enumerate(b))
                count["coefficients"] += 3
                for mass in ((1, 1, 1), (1, 3, 2), (1, 2, 7)):
                    score = sum(m*u for m,u in zip(mass, b, strict=True))
                    required = {j for j,u in enumerate(b) if (u < 0 if score > 0 else u > 0)}
                    for j in required:
                        assert ((score + (large-mass[j])*b[j]) > 0) != (score > 0)
                        count["flips"] += 1
                    count["ties"] += score == 0
                    for mask in range(1, 7):
                        shown = [j for j in range(3) if mask & (1 << j)]
                        hidden = [j for j in range(3) if j not in shown]
                        subtotal = sum(mass[j]*b[j] for j in shown)
                        weight = sum(mass[j] for j in shown)
                        # Check finite extreme completions independently of the limiting test.
                        # Each hidden mass is either 1/large or large. Clear the denominator.
                        vals = [subtotal*large + sum(m*b[j] for m,j in zip(choice, hidden, strict=True))
                                for choice in product((1, large**2), repeat=len(hidden))]
                        outcome = 0 if min(vals)>0 else 1 if max(vals)<=0 else 2
                        if outcome != 2:
                            assert required <= set(shown) and (outcome == 0) == (score > 0)
                        elif required <= set(shown):
                            count["missed_by_adverse_only"] += 1
                        # Scale all three exact limits by the same positive integer.
                        limits.append([subtotal, weight*min(b[j] for j in hidden),
                                       weight*max(b[j] for j in hidden)])
                        decisions.append(outcome)
    a = np.array(limits, dtype=float).T[:, :, None]
    checked = np.array(ext.classify(a, a, np.zeros((1, 1))))[:, :, 0, 0]
    assert (checked.sum(axis=0)==1).all() and checked.argmax(axis=0).tolist() == decisions
    count["transcripts"] = len(decisions)
    print("integer completions", dict(count))


def decimal_checks(lib):
    getcontext().prec = 100
    rng = np.random.default_rng(27018)
    count = Counter()
    def dot(a,b):
        return sum(D(float(p))*D(float(q)) for p,q in zip(a,b,strict=True))
    for c in (6, 7):
        w, x, v = [rng.integers(-3, 4, size=(n,16)).astype(np.float32)/4 for n in (c,17,3)]
        x[0], x[1], x[2] = 0, v[0], -v[0]
        ids = np.array([0, 2, 3, 4, 5])
        y, t = np.resize(ids, len(x)), np.array([5, 2, 0])
        cuts = np.tile([-0.25, 0., 0.125, 0.625], (len(v),1))
        dense.validate(w, x, y)
        dense.validate(w, v, t)
        wm = dense.max_norm(w)
        mv = dense.masses(lib, "fp64", w, v, t, wm)
        bank = cold.query_for(w, mv[0], ids)
        lo, hi = ext.limits(lib, wm, x, y, v, t, mv, bank)
        flags = ext.classify(lo, hi, cuts)
        rlo, rhi = cold.residuals(mv, t)
        for j, vv in enumerate(v):
            val = [dot(row,vv).exp() for row in w]
            r = [z/sum(val) - int(l == t[j]) for l,z in enumerate(val)]
            for l,z in enumerate(r):
                assert D(float(rlo[j,l])) <= z <= D(float(rhi[j,l]))
                count["residuals"] += 1
            for i,xx in enumerate(x):
                h = dot(xx,vv)
                count["H sign "+str(int(h>0)-int(h<0))] += 1
                seen = {a:dot(w[a],xx).exp() for a in ids}
                mean = sum(m*r[a] for a,m in seen.items()) / sum(seen.values())
                hidden = [r[a] for a in range(c) if a not in seen]
                targets = [h*(z-r[y[i]]) for z in (mean, min(hidden), max(hidden))]
                for l,z in enumerate(targets):
                    assert D(float(lo[l,i,j])) <= z <= D(float(hi[l,i,j]))
                    count["limits"] += 1
                for k, cutoff in enumerate(cuts[j]):
                    tau = D(float(cutoff))
                    actual = 1 if max(targets) <= tau else 0 if min(targets) >= tau else 2
                    got = [u[i,j,k] for u in flags]
                    assert sum(got)==1 and (got[actual] or got[3])
                    count["unknown" if got[3] else "classified"] += 1
    print("direct decimal", dict(count))


def boundary(lib):
    w = np.zeros((3,16),np.float32)
    w[:,2] = 4
    x = np.eye(1,16,dtype=np.float32)
    v = x.copy()
    v[0,1] = 1
    y = t = np.array([0])
    cuts = np.array([[.625]])
    mv = dense.masses(lib, "fp64", w, v, t, 4.)
    pool = means.prepare("pooled",w,y,t,mv,1)
    missing = int(np.flatnonzero(pool.slots<0).item())
    before = dense.execute(lib, "fp64",w,x,y,v,t,cuts)
    assert before["flags"].item() and not before["pending"].item()
    for i in range(3):
        ww = w.copy()
        ww[i,:3] = (2,-2,0) if i == 0 else (-2,2,0)
        assert dense.max_norm(ww) == 4 and np.array_equal(ww @ v.T,w @ v.T)
        after = dense.execute(lib,"fp64",ww,x,y,v,t,cuts)
        assert not after["flags"].item() and not after["pending"].item()
        if i == missing:
            assert np.array_equal(ww[pool.ids],w[pool.ids])
    report = cold.compare(lib,(w,x,y,v,t,cuts),1,2)
    floor = report["floor_by_cut"][0]
    assert floor["mandatory_distinct"] == 1 and floor["mandatory_beyond_pool"] == 0
    assert floor["pooled_pending"] == 1 and floor["forced_at_cap"] == 0
    detail, both, unknown = ext.stats(lib,4.,x,y,v,t,cuts,mv,pool,report["screen"]["pooled"],True)
    assert both.item() and not unknown.item() and detail["by_cut"][0]["forced_rows"] == [0]
    print("pool",pool.ids.tolist(),"hidden",missing,"all three singleton changes flip, adverse count one")


def rank_bound():
    # V=e0, known W0=W1=0. Unknown W2 initially zero. Three ambiguous
    # x's require two independent products modulo V in the real model.
    x = [(1,1,0),(1,0,1),(1,F(1,2),F(1,2))]
    def dot(a,b):
        return sum(u*v for u,v in zip(a,b,strict=True))
    for z in product(range(-2,3),repeat=3):
        h = (0,z[2],-z[1]) if any(z[1:]) else (0,1,0)
        target = next(row for row in x if dot(row,h))
        changed = [F(-2*u,dot(target,h)) for u in h]
        assert changed[0] == dot(changed,z) == 0 and dot(changed,target) == -2
        assert 2*dot(x[2],changed) == dot(x[0],changed)+dot(x[1],changed)
    # With only four possible hidden rows the one probe (0,1,2) identifies each.
    heads = [(0,a,b) for a,b in product((0,-2),repeat=2)]
    assert len({dot(w,(0,1,2)) for w in heads}) == 4
    print("rank witness 125 directions, basis size two, restricted four-head family uses one probe")


if __name__ == "__main__":
    dense.CHUNK = ext.reuse.BLOCK = cold.TILE
    lib = dense.load_kernel(Path(sys.argv[1]))
    rational()
    decimal_checks(lib)
    boundary(lib)
    rank_bound()
