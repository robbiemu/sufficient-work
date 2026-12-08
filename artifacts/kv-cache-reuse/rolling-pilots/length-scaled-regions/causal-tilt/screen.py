import json
import math

import numpy as np

from positive import aligned, base, cfg, live, native_cold, raw, root


SCALES = [0.50, 0.65, 0.80, 1., 1.25, 1.50, 1.75]
fixed = ['native-lag-1-raw', 'native-lag-8-raw', 'native-lag-32-raw', 'native-mean-16-raw']


def angles(conf):
    return (np.float32(1.) / np.float32(conf['rope_theta']) **
            (np.arange(0, 128, 2, dtype='f4') / 128)).astype(float)


def external():
    f = angles(json.loads(cfg.read_text()))
    output = {}
    for length in [16384, 32768, 65536]:
        with np.load(raw / f'ruler-{length}' / 'layer_17.npz') as a:
            output[length] = (root.native(a['q'][:, :4]), a['query_positions'])
    return f, output


def candidates(off, h, n, m, q, pos, f, ext, old):
    result = {'previous': old}
    p = int(np.searchsorted(pos, m))
    assert p >= 64 and pos[p-1] == m-1 and pos[off] == n-1
    for shift in (1, 2, 4, 8, 16, 24, 32, 48, 64):
        row, source = q[p-shift, h], pos[p-shift]
        result[f'native-lag-{shift}-raw'] = row / np.sqrt(128)
        result[f'native-lag-{shift}-rot'] = root.rot(row, n-1-source, f) / np.sqrt(128)
    for size in (8, 16, 32, 64):
        data = q[p-size:p, h]
        times = pos[p-size:p]
        result[f'native-mean-{size}-raw'] = data.mean(0) / np.sqrt(128)
        result[f'native-mean-{size}-rot'] = root.rot(data, (n-1-times)[:, None], f).mean(0) / np.sqrt(128)
    for length, (query, times) in ext.items():
        that = query[:, h]
        for phase in (off, off-8, off+8):
            result[f'ruler-{length}-slot-{phase}'] = root.rot(that[phase], n-1-times[phase], f) / np.sqrt(128)
        result[f'ruler-{length}-mean'] = root.rot(that, (n-1-times)[:, None], f).mean(0) / np.sqrt(128)
        result[f'ruler-{length}-mean-16'] = root.rot(that[off-8:off+8], (n-1-times[off-8:off+8])[:, None], f).mean(0) / np.sqrt(128)
    return result


def assess(keys, matrix, c, query, pivlow, anchors, allowance):
    z = (keys-c) @ matrix
    z2 = np.sum(z**2, axis=1) / 2
    cards = list(anchors)
    AM = np.array(list(anchors.values())).astype('f4').astype(float)
    dq = query / np.sqrt(128) - AM
    ui2 = np.sum(np.linalg.solve(matrix, dq.T)**2, axis=0) / 2
    dcenter = dq @ c
    alog = keys @ AM.T
    live_log = keys @ (query / np.sqrt(128)) - pivlow
    live_weights = np.exp(live_log)
    mu = live_weights.sum()
    headers = {}
    records = {}
    for sc in SCALES:
        tilted = alog + z2[:, None] * sc**2
        ls = np.logaddexp.reduce(tilted, axis=0)
        cl = ls + dcenter + ui2 / sc**2 - pivlow
        true_range = np.max(live_log[:, None] - tilted + ls[None, :], axis=0)
        for ix, card in enumerate(cards):
            C, Rexact = math.exp(cl[ix]), math.exp(true_range[ix])
            rec = dict(name=card, sc=sc, C=C, oracle_R=Rexact)
            if card not in records or C < records[card]['C']:
                records[card] = rec
            headers[card,sc] = rec

    sub = {style: sorted([rec for rec in records.values() if style in rec['name']],
                         key=lambda r:r['C'])[:4] for style in ('native', 'ruler', 'previous')}
    sub['fixed_scale'] = sorted([headers[k,1.] for k in fixed], key=lambda r:r['C'])
    sub['fixed_tri_scale'] = sorted([headers[k,s] for k in fixed for s in (0.80,1.0,1.25)], key=lambda r:r['C'])[:4]
    sub['oracle_range'] = sorted(headers.values(), key=lambda r:r['oracle_R'])[:2]
    return dict(mean=mu, allowance=allowance, summary=sub, ratios=sorted(records.values(), key=lambda r:r['C']))


def main():
    kw, value, q, pos = live()
    import serve_root as four
    d = four.d
    d.setup(root.ROOT)
    f, ext = external()
    results = []
    for cal in ('all', 'ruler'):
        grant = json.loads((aligned / f'grant-{cal}.json').read_text())
        for phase, (off, hs) in enumerate(((127,(0,3)), (255,(0,1,3)))):
            keys, ids, omitted, a, mats, cs = native_cold(cal, phase)
            n = int(pos[off]) + 1
            m = (n-64)//128*128
            chosen = d.raw_subset(q[off], kw[:n], np.r_[ids, np.arange(65024,m)], m, n)
            aspec = grant['rows'][phase]['profiles'][1]['variants']
            allowances = next(v['checks'] for v in reversed(aspec) if v['issued'])
            for h in hs:
                anchors = candidates(off,h,n,m,q,pos,f,ext,a[h])
                result = assess(keys[omitted], mats[h].astype('f4').astype(float),
                                cs[h].astype('f4').astype(float), q[off,h], chosen['pivot_low'][h],
                                anchors, allowances[h]['ordinary_allowance_lower'])
                report = dict(cal=cal, off=off, h=h, **result)
                results.append(report)
                print(cal,off,h,'mean',round(result['mean'],6),'allow',round(result['allowance'],6),
                    {k:[(x['name'],x['sc'],round(x['C'],2),round(x['oracle_R'],3)) for x in v[:2]]
                     for k,v in result['summary'].items()}, flush=True)
    from pathlib import Path
    Path(__file__).with_name('screen.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__ == '__main__':
    main()
