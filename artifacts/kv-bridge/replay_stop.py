#!/usr/bin/env python3
"""Li control and a sampled variance certificate on the seventh frozen panel."""
import argparse
import functools
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import replay_li_levels as li


REV = "b8cfa9896a969b7dba3adb365ce7827de0de1aee"
DELTA = EPS = .05
METHODS = ("li", "li_dyadic", "bennett", "bennett_blind")
GRID = li.GRID
HELPER_SHA = "b5dc90148baaec165c78bb14afca2fc4ca678dc581c0249ca54469d9f3406719"
MANIFEST_SHA = "dc42f933d03bc98b079a2dc893b69e333a1761838c9452f58ad5e3487493339b"
PRIOR_SHA = "ab8fda761abfd00cb402fec73c546a0adf701c0e554826c212dc545d3019b53a"


def sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def dev(observed, mean):
    if observed == 0:
        return mean
    if mean == 0:
        return math.inf
    return mean - observed + observed * math.log(observed / mean)


def poisson_upper(x, budget):
    if x == 0:
        return budget
    lo = x
    hi = x + 2 * budget + 2 * math.sqrt(2 * x * budget)
    while dev(x, hi) < budget:
        hi *= 2
    for _ in range(42):
        mid = (lo + hi) / 2
        if dev(x, mid) > budget:
            hi = mid
        else:
            lo = mid
    return hi


def poisson_lower(x, budget):
    if x == 0:
        return 0.
    lo, hi = 0., x
    for _ in range(42):
        mid = (lo + hi) / 2
        if dev(x, mid) > budget:
            lo = mid
        else:
            hi = mid
    return lo


@functools.lru_cache(maxsize=100_000)
def count_bounds(k, log_budget):
    return poisson_lower(k, log_budget), poisson_upper(k, log_budget)


def bennett_exponent(radius, var, bound):
    if radius <= 0:
        return 0.
    if var <= 0:
        return math.inf
    if bound == 0:
        return math.inf
    x = bound * radius / var
    if x < 1.e-5:
        # Alternating Taylor expansion gives a lower bound for 0 <= x <= 1.
        return (radius * radius / var) * (.5 - x / 6)
    return var / (bound * bound) * ((1 + x) * math.log1p(x) - x)


def li_test(ds, c, out, qs, s1, s2, k, tau, vmax, tests):
    lg = math.log(4 * tests / DELTA)
    two = math.log(2) + lg
    dd = tau * (count_bounds(k, two)[1] - k)
    ed = ds + tau * k
    if ed <= dd:
        return False
    rc = vmax + np.linalg.norm(c)
    g = tau * max(0., s2 - 2 * s1 @ c + k * (c @ c))
    b = tau * rc ** 2 * lg
    gplus = ((math.sqrt(2*b) + math.sqrt(2*b + 4 * (g + b/3))) / 2) ** 2
    zeta = math.sqrt(2 * tau * gplus * two) + 2/3 * tau * rc * two
    beta = (zeta + np.linalg.norm(out - c) * dd) / (ed - dd)
    b = tau * vmax ** 2 * lg
    qminus = ((math.sqrt(2*b + 4 * max(0., tau * s2 - b/3)) - math.sqrt(2*b)) / 2)**2
    mlo = math.sqrt((qs + qminus) / (ed + dd))
    return bool(beta <= EPS * mlo)


def level_spend(anchor, level, total=DELTA):
    # The heavy+window anchor is a deterministic function of the fixed query.
    # Telescoping is unnecessary: the possible bonus is paid on at most 32 indices.
    return total * (.1 / len(GRID) + (.9 / 32 if anchor is not None and level < anchor + 32 else 0.))


def bennett_test(ds, c, out, qs, s1, s2, skw, sw1, sw2, k, tau, vmax, head_delta):
    # No argument here contains the dense truth or a light, unsampled value.
    # The fixed split is 1/2 for the vector, 1/6 for each scalar event.
    if vmax == 0 and (qs == 0 or np.linalg.norm(c) == 0):
        # Every pool value vanishes and the known numerator vanishes as well.
        return True
    lg = math.log(6 / head_delta)
    two = math.log(2) + lg
    mu_lo, mu_hi = count_bounds(k, two)
    d_lo = ds + max(skw, tau * mu_lo)
    d_hi = ds + tau * mu_hi
    q_lo = qs
    if vmax > 0:
        q_lo += max(sw2, tau * vmax ** 2 * poisson_lower(max(0., s2) / vmax ** 2, lg))
    if q_lo <= 0:
        return False
    rc = vmax + np.linalg.norm(c)
    cc = c @ c
    observed = (s2 - 2 * (s1 @ c) + k * cc) - (sw2 - 2 * (sw1 @ c) + skw * cc) / tau
    mu_var = min(mu_hi, poisson_upper(max(0., observed) / rc ** 2, lg))
    var = tau ** 2 * rc ** 2 * mu_var
    ed = ds + tau * k
    # Combining Q >= q_lo with the same D used in the ratio yields
    # ||Z_c|| <= eps * sqrt(D * Q_lo) - ||out-c|| * |ed-D|.
    # The right side is concave in D, so both endpoints suffice.
    out_c = np.linalg.norm(out - c)
    radius = min(EPS * math.sqrt(d * q_lo) - out_c * abs(ed - d) for d in (d_lo, d_hi))
    return bennett_exponent(radius, var, tau * rc) >= math.log(4 / head_delta)


def predict(w, v, v2, m, u):
    # Sorting all scores is an offline construction of the exact sample event stream.
    heavy = np.argsort(-w[:m], kind="stable")
    entered = np.argsort(-w[:m] / u, kind="stable")
    bh = np.searchsorted(-w[heavy], -GRID, side="right")
    bs = np.searchsorted(-w[entered] / u[entered], -GRID, side="right")
    tw = w[m:]
    ds, ns, qs = tw.sum(), tw @ v[m:], tw @ v2[m:]
    vmax = math.sqrt(max(v2[:m]))
    s1 = np.zeros(v.shape[1])
    zero = np.zeros_like(s1)
    s2 = skw = sw2 = 0.
    sw1 = np.zeros(v.shape[1])
    h0 = s0 = 0
    ans = {}
    anchor = None
    for j, tau in enumerate(GRID):
        h, s = int(bh[j]), int(bs[j])
        hi, si = heavy[h0:h], entered[s0:s]
        hv, sv = v[hi], v[si]
        hw, sw = w[hi], w[si]
        h2, ss2 = v2[hi], v2[si]
        h_w, h_n, h_q = hw.sum(), hw @ hv, hw @ h2
        ds += h_w
        ns += h_n
        qs += h_q
        s1 += sv.sum(0) - hv.sum(0)
        s2 += ss2.sum() - h2.sum()
        skw += sw.sum() - h_w
        sw1 += sw @ sv - h_n
        sw2 += sw @ ss2 - h_q
        h0, s0 = h, s
        k = s-h
        c = ns / ds
        out = (ns + tau * s1) / (ds + tau * k)
        if anchor is None and ds / tau >= 1 / EPS:
            anchor = j
        if "li" not in ans and li_test(ds,c,out,qs,s1,s2,k,tau,vmax,len(GRID)):
            ans["li"] = j
        if "li_dyadic" not in ans and j % 4 == 0 and li_test(ds,c,out,qs,s1,s2,k,tau,vmax,41):
            ans["li_dyadic"] = j
        if "bennett" not in ans and bennett_test(ds,c,out,qs,s1,s2,skw,sw1,sw2,k,tau,vmax,level_spend(anchor,j)):
            ans["bennett"] = j
        if "bennett_blind" not in ans and bennett_test(ds,c,out,qs,s1,s2,0.,zero,0.,k,tau,vmax,level_spend(anchor,j)):
            ans["bennett_blind"] = j
        if len(ans) == len(METHODS):
            break
    return {k: ans.get(k) for k in METHODS}


def key(row):
    return tuple(row[k] for k in ("prompt", "layer", "group", "position"))


def q95(x):
    return sorted(x)[(95 * len(x) - 1) // 100]


def write_output(path, rows, metadata):
    summary = {}
    for workload in sorted({r["workload"] for r in rows}):
        group = [r for r in rows if r["workload"] == workload]
        summary[workload] = {}
        for method in METHODS:
            samples = [r["methods"][method]["sampled_rows"] for r in group]
            errors = [max(r["methods"][method]["errors_over_rms"]) for r in group]
            summary[workload][method] = dict(
                calls=len(group), p95_rows=q95(samples), mean_rows=sum(samples)/len(samples),
                max_error_over_rms=max(errors),
                fallbacks=sum(r["methods"][method]["fallback"] for r in group),
                rows_lower_than_li=sum(x < r["methods"]["li"]["sampled_rows"] for x,r in zip(samples,group)),
            )
    body = json.dumps({**metadata, "summary":summary, "rows":rows}, separators=(",",":"), allow_nan=False)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(body+"\n")
    tmp.replace(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "old", "output"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--prompts", type=int)
    args = ap.parse_args()
    manifest = json.loads(args.manifest.read_bytes())
    assert sha(li.__file__) == HELPER_SHA
    assert sha(args.manifest) == MANIFEST_SHA
    assert sha(args.old) == PRIOR_SHA
    with gzip.open(args.old,"rt") as stream:
        previous = json.load(stream)
    assert previous["revision"] == REV
    assert previous["manifest_sha256"] == sha(args.manifest)
    old = {key(r):r for r in previous["rows"] if r["epsilon"] == EPS}
    metadata = dict(revision=REV, manifest_sha256=MANIFEST_SHA, prior_sha256=PRIOR_SHA,
        helper_sha256=HELPER_SHA, source_sha256=sha(__file__), numpy=np.__version__,
        command=["python3","-B","replay_stop.py","CAPTURE_ROOT","MANIFEST","PRIOR_RECEIPT","OUTPUT"],
        epsilon=EPS, delta_per_head=DELTA)
    rows = []
    for pidx,p in enumerate(manifest["prompts"][:args.prompts]):
        for name, expected in p["layer_file_sha256"].items():
            path = args.captures/p["id"]/name
            assert sha(path) == expected
            layer = int(path.stem.rsplit("_",1)[1])
            with np.load(path,allow_pickle=False) as f:
                assert f["query_positions"].tolist() == p["query_positions"]
                qq, kk, vv = (f[k] for k in ("q","k","v"))
            for g in range(2):
                keys, values = li.decode(kk[:,g]), li.decode(vv[:,g])
                v2 = np.einsum("ij,ij->i",values,values)
                for offset in manifest["primary_offsets"]:
                    pos = p["query_positions"][offset]
                    n = pos+1
                    m = (n-64)//128*128
                    q = li.decode(qq[offset,g*6:g*6+6])
                    scores = q @ keys[:n].T / math.sqrt(q.shape[1])
                    pivot = scores.max(axis=1)
                    w = np.exp(scores-pivot[:,None])
                    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([7,pidx,layer,g,pos])))
                    u = 1. - rng.random(m)
                    levels = [predict(wh,values[:n],v2[:n],m,u) for wh in w]
                    # Holdout truths enter only after every method has returned all six levels.
                    truth = (w @ values[:n]) / w.sum(1)[:,None]
                    rms = np.sqrt((w @ v2[:n]) / w.sum(1))
                    row = dict(workload=p["workload"],prompt=p["id"],layer=layer,group=g,position=pos,
                               offset=offset,n=n,pool=m,methods={})
                    prior = old[key(row)]
                    assert prior["levels"] == [head["li"] for head in levels]
                    assert np.allclose(prior["shifts"],pivot,rtol=0,atol=1.e-12)
                    for method in METHODS:
                        js = [head[method] for head in levels]
                        mask = np.zeros(m,dtype=bool)
                        errors = []
                        for h,j in enumerate(js):
                            if j is None:
                                mask[:] = True
                                errors.append(0.)
                                continue
                            tau = GRID[j]
                            sample = w[h,:m] >= tau * u
                            mask |= sample
                            ids = np.nonzero(sample)[0]
                            ht = np.maximum(w[h,ids],tau)
                            tail = w[h,m:]
                            out = (ht @ values[ids] + tail @ values[m:n]) / (ht.sum()+tail.sum())
                            errors.append(float(np.linalg.norm(out-truth[h])/rms[h]))
                        row["methods"][method] = dict(levels=js, fallback=any(j is None for j in js),
                            sampled_rows=int(mask.sum()),errors_over_rms=errors)
                    assert row["methods"]["li"]["sampled_rows"] == prior["sampled_rows"]
                    assert abs(max(row["methods"]["li"]["errors_over_rms"])-prior["worst_rms_error"]) < 1.e-11
                    rows.append(row)
            print(f"{p['id']} layer {layer} complete, {len(rows)} calls",flush=True)
    write_output(args.output,rows,metadata)


if __name__ == "__main__":
    main()
