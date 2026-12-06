#!/usr/bin/env python3
"""Offline value-scale stop replay of Li v1 §§4, A.1 and A.9 on the 32K BF16 panel."""
import argparse
import functools
import hashlib
import json
import math
from pathlib import Path
import numpy as np

MANIFEST = Path("artifacts/kv_decoder_fresh_continuation_manifest.json")
EPS = (.05, .1, .2, .3)
GRID = np.exp2(-np.arange(161)/4)
LG = math.log(161*4/.05)
L = math.log(2) + LG


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def decode(word):
    return (word.astype("u4") << 16).view("f4").astype("f8")


@functools.lru_cache(None)
def chernoff(k):
    # Upper distance always dominates. For equal distance, the KL below k is larger.
    if k == 0:
        return L
    a, b = 0., 2*k+4*L
    for _ in range(60):
        d = (a+b)/2
        if d-k*math.log1p(d/k) <= L:
            a = d
        else:
            b = d
    return b


def stop(w, v, v2, m, unif):
    """Exact-score rule for a single head. Use cumulative additions, then check directly."""
    vmax = math.sqrt(max(v2[:m]))
    win = w[m:]
    dw, nw, qw = win.sum(), win@v[m:], win@v2[m:]
    ds, ns, qs = dw, nw.copy(), qw
    truth = w@v / w.sum()
    rms = math.sqrt(w@v2 / w.sum())
    heavy = np.argsort(-w[:m], kind="stable")
    tested = np.argsort(-w[:m]/unif, kind="stable")
    bh = np.searchsorted(-w[heavy], -GRID, side="right")
    bs = np.searchsorted(-w[tested]/unif[tested], -GRID, side="right")
    light_n = np.zeros(128)
    light_q = 0.
    h0 = s0 = 0
    ans = {}
    for level, tau in enumerate(GRID):
        h, s = bh[level], bs[level]
        group = heavy[h0:h]
        entering = tested[s0:s]
        ds += w[group].sum()
        ns += w[group]@v[group]
        qs += w[group]@v2[group]
        light_n += v[entering].sum(0) - v[group].sum(0)
        light_q += v2[entering].sum() - v2[group].sum()
        s0,h0=s,h
        k = int(s-h)
        est_d = ds+tau*k
        dd = tau*chernoff(k)
        if est_d <= dd:
            continue
        c = ns/ds
        out = (ns+tau*light_n)/est_d
        rc = vmax+np.linalg.norm(c)
        g = tau*max(0., light_q-2*light_n@c+k*(c@c))
        b = tau*rc**2*LG
        gplus = ((math.sqrt(2*b)+math.sqrt(2*b+4*(g+b/3)))/2)**2
        zeta = math.sqrt(2*tau*gplus*L)+2/3*tau*rc*L
        beta = (zeta+np.linalg.norm(out-c)*dd)/(est_d-dd)
        b = tau*vmax**2*LG
        qminus = ((math.sqrt(2*b+4*max(0.,tau*light_q-b/3))-math.sqrt(2*b))/2)**2
        mlo = math.sqrt((qs+qminus)/(est_d+dd))
        for eps in EPS:
            if eps in ans or beta>eps*mlo:
                continue
            sample = w[:m] >= tau*unif
            assert int(sample.sum()) == s
            ht = np.where(sample, np.maximum(w[:m],tau), 0.)
            direct = (nw+ht@v[:m])/(dw+ht.sum())
            assert np.linalg.norm(direct-out) <= 1.e-11*rms
            ans[eps] = (level, float(np.linalg.norm(direct-truth)/rms))
        if len(ans)==len(EPS):
            return ans
    raise RuntimeError("Replay reached exact fallback. Charge a full scan before proceeding.")


def leaves(k, spatial):
    m = len(k)
    perm = np.arange(m)
    if spatial:
        from replay_kv_region_index import spatial_members
        end = m//1024*1024
        perm[:end]=spatial_members(k[:end]).ravel()
    group = k[perm].reshape(-1,32,128)
    center = group.mean(1)
    radius = np.linalg.norm(group-center[:,None],axis=-1).max(1)
    return perm, center, radius


def diagnostics(logw, uniforms, ball, n):
    """All variables already in shared head scale log(w/tau_h). Flat 32-row sidecar."""
    logu = np.log(uniforms).reshape(-1,32)
    logw = logw.reshape(-1,32)
    peak = logw.max(1)
    assert np.all(peak<=ball+1.e-8)
    sample = logw>=logu
    necessary = int(sample.any(1).sum())*32
    maximum_row = peak[:,None]>=logu
    whole = int(maximum_row.any(1).sum())*32
    geom = ball[:,None]>=logu
    assert np.all(maximum_row | ~sample) and np.all(geom | ~maximum_row)
    sampled = int(sample.sum())
    header = 384*len(peak)
    def over(count):
        return (256*(count-sampled) + header)/(512*n)
    return dict(sampled_rows=sampled,whole_necessary_over=over(necessary),
                whole_maximum_over=over(whole),row_maximum_over=over(int(maximum_row.sum())),
                ball_over=over(int(geom.sum())),ball_rows=int(geom.sum()))


def replay(root, spatial):
    rows=[]
    for pidx,p in enumerate(json.loads(MANIFEST.read_text())["prompts"]):
        for name, expected in p["layer_file_sha256"].items():
            file = root/p["id"]/name
            assert sha(file)==expected
            layer = int(Path(name).stem.split("_")[-1])
            with np.load(file) as f:
                assert f["query_positions"].tolist()==p["query_positions"]
                kk,qq,vv=f["k"],f["q"],f["v"]
            for g in range(2):
                m = -1
                for j,pos in enumerate(p["query_positions"]):
                    n=pos+1
                    k=decode(kk[:n,g])
                    v=decode(vv[:n,g])
                    v2=np.einsum("ij,ij->i",v,v)
                    q=decode(qq[j,g*6:g*6+6])
                    scores=q@k.T / math.sqrt(128)
                    ref=scores.max(1)
                    logw=scores-ref[:,None]
                    if m!=(n-64)//128*128:
                        m=(n-64)//128*128
                        perm, c, r=leaves(k[:m],spatial)
                    rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence([7,pidx,layer,g,pos])))
                    uniforms=1.-rng.random(m)
                    rules=[stop(np.exp(wh),v,v2,m,uniforms) for wh in logw]
                    ball=(q@c.T+np.linalg.norm(q,axis=1)[:,None]*r)/math.sqrt(128)-ref[:,None]
                    for eps in EPS:
                        js=[rule[eps][0] for rule in rules]
                        shift=-np.log(GRID[js])[:,None]
                        d=diagnostics((logw[:,:m]+shift).max(0)[perm],uniforms[perm],
                                      (ball+shift).max(0),n)
                        rows.append(dict(workload=p["workload"],prompt=p["id"],layer=layer,group=g,
                                         offset=pos-p["query_positions"][0],n=n,pool=m,
                                         epsilon=eps,levels=js,
                                         worst_rms_error=max(rule[eps][1] for rule in rules),**d))
    return rows


def summarize(rows):
    def stats(v):
        v=np.sort(np.array(v).ravel())
        return dict(min=float(v[0]),p50=float(v[(len(v)-1)//2]),
                    p95=float(v[(95*len(v)-1)//100]),max=float(v[-1]))
    result=[]
    for name in sorted({r['workload'] for r in rows}):
        for eps in EPS:
            subset=[r for r in rows if r['workload']==name and r['epsilon']==eps]
            col=lambda key: np.array([r[key] for r in subset])
            floor=84*col('pool')/(512*col('n'))
            cost={}
            for key in ['whole_necessary_over','whole_maximum_over','row_maximum_over','ball_over']:
                cost[key]=dict(below_scan_floor=int((col(key)<floor).sum()),**stats(col(key)))
            result.append(dict(workload=name,epsilon=eps,groups=len(subset),
                head_level=stats(col('levels')),sampled_pool_fraction=stats(col('sampled_rows')/col('pool')),
                full_ball_groups=int((col('ball_rows')==col('pool')).sum()),
                max_rms_error=max(col('worst_rms_error')),cost=cost))
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--spatial",action="store_true")
    args=parser.parse_args()
    rows=replay(args.root,args.spatial)
    print(json.dumps(dict(manifest_sha256=sha(MANIFEST),spatial=args.spatial,
                          summary=summarize(rows),rows=rows),indent=2))
