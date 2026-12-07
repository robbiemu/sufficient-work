"""Direct-mask independent audit. Pass --all to cover all 256 calls."""
import argparse
import functools
import json
import math
from pathlib import Path

import numpy as np


def scalar_endpoint(x, log_p, upper):
    if x == 0:
        return log_p if upper else 0.
    def deviation(mu):
        if mu == 0.:
            return math.inf
        return x * math.log(x / mu) + mu - x
    if upper:
        left, right = x, 2*x + log_p + 1.
        while deviation(right) <= log_p:
            right *= 2
    else:
        left, right = 0., x
    for _ in range(61):
        mid = (left+right) / 2
        less = deviation(mid) < log_p
        if less == upper:
            left = mid
        else:
            right = mid
    return right if upper else left


@functools.lru_cache(None)
def count(x, log_p):
    return scalar_endpoint(x, log_p, False), scalar_endpoint(x, log_p, True)


def bf16(bits):
    return (bits.astype(np.uint32) * 65536).view(np.float32).astype(np.float64)


def direct_head(w, v, f, m, u):
    levels = 2. ** (-np.arange(161)/4)
    pool = w[:m]
    window = np.arange(m, len(w))
    vmax = np.sqrt(f[:m].max())
    tau_at_entry = np.zeros(m)
    anchor = None
    result, idxs, outputs = {}, {}, {}
    ev = 0
    for j,t in enumerate(levels):
        hits = pool >= t*u
        new = hits & (tau_at_entry == 0.)
        tau_at_entry[new] = t
        light = np.flatnonzero(hits & (pool < t))
        known = np.r_[window, np.flatnonzero(pool >= t)]
        dw = w[known].sum()
        qh = w[known] @ f[known]
        nk = w[known] @ v[known]
        c = nk / dw
        k = len(light)
        den = dw + t*k
        y = (nk+t*v[light].sum(axis=0))/den
        R = vmax + np.linalg.norm(c)
        current_lights = pool[light]
        lower = tau_at_entry[light] * u[light]
        assert np.all(lower <= current_lights)
        entered_later = tau_at_entry[light] < 1
        assert np.all(lower[entered_later] > 2**(-.25)*current_lights[entered_later])
        gap = np.linalg.norm(y-c)
        d2 = (v[light]-c)**2
        d2 = d2.sum(axis=1)
        l2 = f[light]
        if anchor is None and dw/t >= 20:
            anchor = j
        prob = .05*(.1/161 + (.9/32 if anchor is not None and anchor <= j < anchor+32 else 0))
        for arm in ('li','li_dyadic','bennett','bennett_blind','entry'):
            if arm in result or (arm == 'li_dyadic' and j % 4):
                continue
            if arm.startswith('li'):
                budget = .05/(4*(161 if arm == 'li' else 41))
                L = -math.log(budget)
                Lt = L + math.log(2)
                dd = t*(count(k, Lt)[1]-k)
                if dd >= den:
                    continue
                b = t*R**2 * L
                G = .25*(math.sqrt(2*b) + math.sqrt(2*b+4*(t*d2.sum()+b/3)))**2
                z = math.sqrt(2*t*G*Lt)+2*t*R*Lt/3
                b = t*vmax**2*L
                q = .25*(math.sqrt(2*b+4*max(0.,t*l2.sum()-b/3))-math.sqrt(2*b))**2
                accept = (z+gap*dd)/(den-dd) <= .05*math.sqrt((qh+q)/(den+dd))
            else:
                L = math.log(6/prob)
                cnt_lo, cnt_hi = count(k, L+math.log(2))
                l = {'bennett':current_lights,'entry':lower,'bennett_blind':np.zeros(k)}[arm]
                dlo = dw+max(l.sum(),t*cnt_lo)
                dhi = dw+t*cnt_hi
                qlo = qh+max(l@l2, t*vmax**2*scalar_endpoint(l2.sum()/vmax**2,L,False))
                proxy = np.dot(1-l/t, d2)/R**2
                variance = (t*R)**2*min(cnt_hi,scalar_endpoint(proxy,L,True))
                r = min(.05*math.sqrt(d*qlo)-gap*abs(den-d) for d in (dlo,dhi))
                if r <= 0: 
                    continue
                a = t*R*r/variance
                exponent = variance/(t*R)**2 *((1+a)*math.log1p(a)-a)
                accept = exponent >= math.log(4/prob)
            if accept:
                result[arm] = j
                idxs[arm] = hits
                outputs[arm] = y
        ev += 1
        if len(result) == 5:
            break
    assert len(result) == 5
    return result, idxs, outputs, ev


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('manifest',type=Path)
    parser.add_argument('receipt',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--all',action='store_true')
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    source = json.loads(args.receipt.read_text())
    expected = {(r['prompt'],r['layer'],r['group'],r['position']): r for r in source['rows']}
    result, err, visits = [], 0., 0
    for pidx,p in enumerate(manifest['prompts']):
        for lidx,fn in enumerate(p['layer_file_sha256']):
            layer = int(Path(fn).stem.split('_')[-1])
            with np.load(args.root / p['id'] / fn) as data:
                qs, ks, vs = [data[key] for key in ('q','k','v')]
            groups = (0,1) if args.all else ((pidx+lidx)%2,)
            for g in groups:
                keys, values = bf16(ks[:,g]), bf16(vs[:,g])
                normsq = np.einsum('ij,ij->i', values, values)
                offsets = manifest['primary_offsets']
                if not args.all:
                    offsets = [offsets[(pidx+3*lidx)%len(offsets)]]
                for off in offsets:
                    pos = p['query_positions'][off]
                    n = pos+1
                    m = (n-64)//128*128
                    q = bf16(qs[off,6*g:6*g+6])
                    scores = (q @ keys[:n].T) / math.sqrt(keys.shape[1])
                    w = np.exp(scores-scores.max(axis=1,keepdims=True))
                    seed = np.random.SeedSequence([7,pidx,layer,g,pos])
                    u = 1-np.random.Generator(np.random.PCG64(seed)).random(m)
                    outputs = [direct_head(wh, values[:n], normsq[:n], m, u) for wh in w]
                    visits += sum(out[3] for out in outputs)
                    truth = (w @ values[:n])/w.sum(axis=1)[:,None]
                    rms = np.sqrt((w @ normsq[:n])/w.sum(axis=1))
                    row = expected[p['id'],layer,g,pos]
                    for arm in outputs[0][0]:
                        js = [s[0][arm] for s in outputs]
                        sampled = sum(np.logical_or.reduce([s[1][arm] for s in outputs]).astype(np.int32)).item()
                        errors = np.linalg.norm([s[2][arm]-y for s,y in zip(outputs,truth)],axis=1)/rms
                        if arm == 'entry':
                            result.append([p['id'],layer,g,pos,js,sampled,float(max(errors))])
                        else:
                            ref = row['methods'][arm]
                            assert js == ref['levels']
                            assert sampled == ref['sampled_rows']
                            de = max(abs(errors-ref['errors_over_rms']))
                            assert de < 1e-12
                            err = max(err, de)
        print(p['id'],len(result),flush=True)
    receipt = dict(group_calls=len(result),head_calls=6*len(result),levels_recomputed=visits,
                   maximum_abs_difference_in_normalized_error=err,first_entry=result)
    args.output.write_text(json.dumps(receipt,separators=(',',':'))+'\n')
    print({k:v for k,v in receipt.items() if k!='first_entry'},flush=True)


if __name__ == '__main__':
    main()
