import math
import json

import numpy as np

from screen import base, candidates, external, live, native_cold, root


def split(order_fit, level):
    rows = len(order_fit)
    groups = [np.arange(rows)]
    for i in range(level):
        temp = []
        for bucket in groups:
            xy = order_fit[bucket]
            axis = np.argmax(np.var(xy,axis=0))
            pick = len(bucket)//2
            ix = np.argpartition(xy[:,axis], pick)
            temp += [bucket[ix[:pick]],bucket[ix[pick:]]]
        groups = temp
    return groups


def summary(z, groups, sizes):
    mins, maxs, means, radii, residual = [], [], [], [], []
    for ids in groups:
        c = z[ids]
        mean = c.mean(axis=0)
        mins.append(c.min(axis=0)); maxs.append(c.max(axis=0)); means.append(mean)
        radii.append(np.linalg.norm(c-mean,axis=1).max())
        residual.append([np.linalg.norm(c[:,p:],axis=1).max() for p in sizes])
    return tuple(np.array(a) for a in (mins,maxs,means,radii,residual))


def lower_distance(sums, u, scale, sizes):
    mins, maxs, means, radii, residual = sums
    gap = np.maximum(np.maximum(mins*scale-u,u-maxs*scale),0)
    box = (gap**2).cumsum(axis=1)
    rad = np.maximum(0.,np.array([np.linalg.norm(u[p:]) for p in sizes])-residual*scale)
    best = {p: np.min((box[:,p-1] if p else 0.)+rad[:,ix]**2) for ix,p in enumerate(sizes)}
    best['balls'] = np.min(np.maximum(0.,np.linalg.norm(u-means*scale,axis=1)-radii*scale)**2)
    return best


def show(cal,ph,off,h,anchors,kk,query,piv,cs,mats):
    c = cs[h].astype('f4').astype(float)
    M = mats[h].astype('f4').astype(float)
    z0 = (kk-c) @ M
    ma = anchors['native-mean-64-rot']
    diffs = np.stack([v-ma for n,v in anchors.items() if n.endswith('-rot') or n.startswith('ruler')])
    us = np.linalg.solve(M,diffs.T).T
    zp = np.linalg.eigh(z0.T@z0)[1][:,::-1]
    up = np.linalg.eigh(us.T@us)[1][:,::-1]
    v_rand = np.linalg.qr(np.random.default_rng(0x516).normal(size=(128,128)))[0]
    values = {}
    for style, basis in [('query',up), ('key',zp), ('orig',np.eye(128)), ('rand',v_rand)]:
        xt = z0@basis
        sizes = [0,4,8,16,32,64,128]
        groups={level:summary(xt,split(xt[:,:8],level),sizes) for level in [0,3,6,8,10]}
        memo = {}
        for ac in ('native-mean-64-rot','native-lag-1-rot','previous','ruler-65536-mean-16','ruler-32768-mean'):
            a=anchors[ac].astype('f4').astype(float)
            d=query/np.sqrt(128)-a
            u0 = np.linalg.solve(M,d) @ basis
            linear = kk@a
            known = np.sum(xt**2,axis=1)*.5
            zm = np.linalg.norm(u0)**2*.5
            full = {}
            for scale in [.50,.65,.80,1.0,1.25]:
                u = u0 / scale
                z = xt*scale
                log_c = np.logaddexp.reduce(linear + known*scale**2) + d@c + zm/scale**2 - piv
                closest = np.min(np.sum((z-u)**2,axis=1))
                opt = math.exp(log_c - closest*.5)
                table = {}
                for level, pools in groups.items():
                    projected = lower_distance(pools,u,scale,sizes)
                    table[level] = {sub: math.exp(log_c - low*.5) for sub,low in projected.items()}
                full[scale] = dict(C=math.exp(log_c),oracle_R=opt,table=table)
            memo[ac] = full
        values[style] = memo
    print(cal,off,h, {axis:min(((r,ac,scale,l,sub) for ac,a in v.items() for scale,x in a.items()
                    for l,b in x['table'].items() for sub,r in b.items()),key=lambda t:t[0]) for axis,v in values.items()}, flush=True)
    return dict(cal=cal,off=off,h=h,values=values)


def run():
    import serve_root as four
    from pathlib import Path
    from argparse import ArgumentParser

    par = ArgumentParser()
    par.add_argument('--cal', default='all', choices=['all','ruler'])
    par.add_argument('--heads',default='0,3:0,1,3')
    args=par.parse_args()
    kw, unused, q, pos = live()
    f, ext = external()
    d=four.d
    d.setup(root.ROOT)
    results=[]
    for phase, (off, heads) in enumerate(zip((127,255),args.heads.split(':'))):
        if not heads: continue
        keys, ids, om, a, mats, cs = native_cold(args.cal, phase)
        n = int(pos[off])+1
        m = (n-64)//128*128
        picked=d.raw_subset(q[off],kw[:n],np.r_[ids,np.arange(65024,m)],m,n)
        for h in map(int,heads.split(',')):
            anchors = candidates(off,h,n,m,q,pos,f,ext,a[h])
            results.append(show(args.cal,phase,off,h,anchors,keys[om],q[off,h],picked['pivot_low'][h],cs,mats))
            Path(__file__).with_name(f'support-{args.cal}.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__ == '__main__':
    run()
