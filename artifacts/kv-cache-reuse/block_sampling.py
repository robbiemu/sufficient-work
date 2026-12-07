#!/usr/bin/env python3
"""Optimistic exact-mass replay of Poisson sampling by entire value block."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from replay_join import key_order, sha, write_gzip
from replay_leaf_width import read_operands, stats
from replay_stop import EPS, GRID, bennett_exponent, count_bounds, level_spend, poisson_lower, poisson_upper
import replay_li_levels as li


def block_stop(w, val, moment, tail_w, tail_v, tail_e, u, raw_vmax, mean_vmax):
    """Population atoms are exact weighted means with a separate RMS moment."""
    order = np.argsort(-w/u, kind="stable")
    heavy = np.argsort(-w, kind="stable")
    end = np.searchsorted(-w[order]/u[order], -GRID, side="right")
    heavy_end = np.searchsorted(-w[heavy], -GRID, side="right")
    vector_square = np.einsum("ij,ij->i", val, val)
    known_d = tail_w.sum()
    known_n = tail_w @ tail_v
    known_q = tail_w @ tail_e
    light_sum = np.zeros(val.shape[1])
    weighted_sum = np.zeros_like(light_sum)
    light_w = light_l2 = light_e = light_wl2 = light_we = 0.
    last = hn = 0
    anchor = None
    raw_bound = raw_vmax ** 2
    for j, tau in enumerate(GRID):
        h, x = int(heavy_end[j]), int(end[j])
        is_heavy, enters = heavy[hn:h], order[last:x]
        wh, we = w[is_heavy], w[enters]
        vh, ve = val[is_heavy], val[enters]
        known_d += wh.sum()
        hn_vec = wh @ vh
        he = wh @ moment[is_heavy]
        known_n += hn_vec
        known_q += he
        light_sum += ve.sum(0) - vh.sum(0)
        weighted_sum += we @ ve - hn_vec
        light_w += we.sum() - wh.sum()
        light_l2 += vector_square[enters].sum() - vector_square[is_heavy].sum()
        light_wl2 += we @ vector_square[enters] - wh @ vector_square[is_heavy]
        light_e += moment[enters].sum() - moment[is_heavy].sum()
        light_we += we @ moment[enters] - he
        hn, last = h, x
        k = x-h
        ed = known_d + tau*k
        if known_d <= 0 or raw_bound <= 0:
            continue
        center = known_n / known_d
        out = (known_n + tau * light_sum) / ed
        if anchor is None and known_d/tau >= 1/EPS:
            anchor = j
        budget = level_spend(anchor, j)
        log_eta = math.log(6/budget)
        count_lo, count_hi = count_bounds(k, log_eta+math.log(2.))
        d_lo = known_d + max(light_w, tau*count_lo)
        d_hi = known_d + tau*count_hi
        q_lo = known_q + max(light_we, tau*raw_bound*poisson_lower(max(0., light_e)/raw_bound, log_eta))
        if q_lo <= 0:
            continue
        radius_unit = mean_vmax + np.linalg.norm(center)
        if radius_unit <= 0:
            return j, out
        c2 = center @ center
        proxy = (light_l2 - 2*light_sum @ center + k*c2) - (
            light_wl2 - 2*weighted_sum @ center + light_w*c2)/tau
        variance = (tau*radius_unit)**2 * min(count_hi,
            poisson_upper(max(0., proxy)/radius_unit**2, log_eta))
        correction = np.linalg.norm(out - center)
        radius = min(EPS*math.sqrt(d*q_lo) - correction*abs(ed-d) for d in (d_lo, d_hi))
        if bennett_exponent(radius, variance, tau*radius_unit) >= math.log(4/budget):
            return j, out
    return None, None


def evaluate(q, keys, values, v2, m, order, width, seed):
    dot = q @ keys.T / math.sqrt(q.shape[1])
    w = np.exp(dot - dot.max(1, keepdims=True))
    denom = w.sum(1)
    dense = (w @ values) / denom[:, None]
    rms = np.sqrt((w @ v2)/denom)
    w_blocked = w[:, order].reshape(len(q), -1, width)
    regions = values[order].reshape(-1, width, values.shape[1])
    l2 = v2[order].reshape(-1,width)
    mass = w_blocked.sum(2)
    true_n = np.einsum("hni,nid->hnd", w_blocked, regions)
    true_q = np.einsum("hni,ni->hn", w_blocked, l2)
    assert np.allclose(true_n.sum(1) + w[:, m:] @ values[m:], w @ values)
    assert np.allclose(true_q.sum(1) + w[:, m:] @ v2[m:], w @ v2)
    means = np.divide(true_n, mass[:, :, None], out=np.zeros_like(true_n), where=mass[:, :, None]>0)
    moment = np.divide(true_q, mass, out=np.zeros_like(true_q), where=mass>0)
    scale = np.maximum(mass.max(1), w[:, m:].max(1))
    mass, tail = mass/scale[:,None], w[:,m:]/scale[:,None]
    u = 1.-np.random.default_rng(np.random.SeedSequence(seed)).random(m//width)
    vmax = math.sqrt(v2[:m].max())
    oracle_v = np.linalg.norm(means, axis=2).max(1)
    modes = {}
    for name, bounds in (("known_global_vmax", np.full(len(q),vmax)), ("oracle_block_vmax", oracle_v)):
        found = [block_stop(mass[h],means[h],moment[h],tail[h],values[m:],v2[m:],u,vmax,bounds[h])
                 for h in range(len(q))]
        stop = [f[0] for f in found]
        fallback = any(j is None for j in stop)
        if fallback:
            selected = m//width
        else:
            selected = int((mass >= GRID[stop,None]*u).any(0).sum())
        errors = [float(np.linalg.norm(o-y)/r) if j is not None and r > 0 else 0.
                  for (j,o),y,r in zip(found,dense,rms)]
        modes[name] = {"levels": stop, "blocks": selected, "rows": selected*width+len(values)-m,
                       "fallback": fallback, "error": max(errors)}
    return modes


def replay(args):
    pin = json.loads(args.manifest.read_bytes())
    rows = []
    for pidx, prompt in enumerate(pin["prompts"]):
        if args.prompt and prompt["id"] not in args.prompt:
            continue
        for file, checksum in prompt["layer_file_sha256"].items():
            layer = int(file.split("_")[-1].split(".")[0])
            if args.layer and layer not in args.layer:
                continue
            qq, kk, vv = read_operands(args.captures, prompt, file, checksum)
            for g in range(2):
                keys, values = li.decode(kk[:,g]), li.decode(vv[:,g])
                v2 = np.einsum("ij,ij->i",values,values)
                order_by_pool = {}
                for offset in (args.offset if args.offset else pin["primary_offsets"]):
                    if offset >= len(prompt["query_positions"]):
                        continue
                    pos = prompt["query_positions"][offset]
                    n = pos+1
                    m = (n-64)//128*128
                    if m not in order_by_pool:
                        order_by_pool[m] = {"chronological": np.arange(m), "spatial": key_order(keys[:m])}
                    modes = {}
                    for kind in args.layout:
                        for width in args.width:
                            seed = [17,pidx,layer,g,pos,width]
                            for method, results in evaluate(li.decode(qq[offset,6*g:6*g+6]),keys[:n],
                                                           values[:n],v2[:n],m,order_by_pool[m][kind],width,seed).items():
                                modes[f"{kind}/{width}/{method}"] = results
                    rows.append(dict(prompt=prompt["id"],workload=prompt["workload"],layer=layer,group=g,
                                     offset=offset,position=pos,n=n,pool=m,modes=modes))
            print(prompt["id"],layer,flush=True)
    return rows


def summarize(rows):
    out = {}
    for workload in sorted({r["workload"] for r in rows}):
        part = [r for r in rows if r["workload"] == workload]
        out[workload] = {k:{
            "exact_KV_share": stats(r["modes"][k]["rows"]/r["n"] for r in part),
            "blocks": stats(r["modes"][k]["blocks"] for r in part),
            "fallbacks": sum(r["modes"][k]["fallback"] for r in part),
            "maximum_observed_RMS_error": max(r["modes"][k]["error"] for r in part),
        } for k in part[0]["modes"]}
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("captures","manifest","output"):
        p.add_argument(name,type=Path)
    p.add_argument("--prompt",nargs="+")
    p.add_argument("--layer",nargs="+",type=int)
    p.add_argument("--offset",nargs="+",type=int)
    p.add_argument("--width",nargs="+",type=int,default=[8,32,128])
    p.add_argument("--layout",nargs="+",choices=["chronological","spatial"],default=["chronological","spatial"])
    args=p.parse_args()
    rows=replay(args)
    write_gzip(args.output,{"source_sha256":sha(Path(__file__)),"manifest_sha256":sha(args.manifest),
                            "summary":summarize(rows),"rows":rows})


if __name__ == "__main__":
    main()
