"""Frozen teacher-forced-capture schedule and offline directed check."""
import argparse
from pathlib import Path
from hashlib import sha256
from io import BytesIO
import json
import numpy as np

from integer_oracle import Capture, compare, validate, geom, common, up, down, norm_bounds
from kv_cert_intervals import scores,exp_bounds,positive_sum_bounds

MANIFESTS = {
    'deeper': 'd21a29ef7c3156f69f6a4750aeed7aadda2a0ffa78784ec8da5353066e7c8f90',
    'expanded': 'edbc9575d53c7d9a2960ac9c90010b26ff8b220b22699379a4770e3f2111793a'}

def extend(a,q,k,v):
    """Reuse the seal, updating every bound involving newly visible rows."""
    assert a.rows<=len(k)<=a.tiles*128 and a.tiles==a.sealed_tiles+1
    a.rows=len(k)
    a.q,a.k,a.v=q,k,v
    a.q64,a.k64,a.v64=map(common.widen,(q,k,v))
    for x in (a.q64,a.k64[a.end:],a.v64[a.end:]): validate(x)
    kp,vp = [np.pad(x[a.end:],((0,128-len(x)+a.end),(0,0))) for x in (a.k64,a.v64)]
    kn=common.row_norm_upper(kp.reshape(4,32,128))
    vr,vo=geom(vp)
    g=common.upper32(np.stack((kn,kn,vr,np.minimum(vo,8*vr))))
    a.metadata[:4,a.pages:]=g
    a.vscale=max(a.vscale,float(common.lower32(norm_bounds(vp)[0].max())))
    a.uscale=max(a.uscale,float(common.upper32(vr.max())))
    assert not a.uscale or 2.**-34<=a.vscale<=a.uscale<=2.**22
    a.tol=float(common.upper32(up(.05*a.vscale))) if a.uscale else 0.

def audit(a):
    """All policies see only the final audit, after all repairs are complete.

    n is the FP64 dot of lower weights with BF16 V. Each term suffers
    <=65537 ordinary multiply/add roundings. Its norm radius after summing
    is <=gamma_65537*sum(wu)*maxnorm(V) plus 2^-900 across coordinates.
    Weight widths contribute independently by triangle.
    """
    sl,su=scores(a.q64,a.k64)
    pivot=su.max(1,keepdims=True)
    wl,wu=exp_bounds(down(sl-pivot),up(su-pivot))
    zl,zu=positive_sum_bounds(wl)[0],positive_sum_bounds(wu)[1]
    n=wl@a.v64
    vl,vh=(z.max() for z in norm_bounds(a.v64))
    widths=positive_sum_bounds(up(wu-wl))[1]
    r=up(up(up(2.**-35*zu+widths)*vh)+2.**-900)
    def check(ys):
        out={}
        for key,y in ys.items():
            low,high=np.minimum(zl[:,None]*y,zu[:,None]*y),np.maximum(zl[:,None]*y,zu[:,None]*y)
            center=norm_bounds(np.maximum(up(n-down(low)),up(up(high)-n)))[1]
            out[key] = up(up(center+r)/down(zl*vl)) if vl else np.zeros(6)
        return out
    return check

def run(folder,digest,steps=16,formats=(10,9,8)):
    payload=(folder/'manifest.json').read_bytes()
    assert sha256(payload).hexdigest()==digest
    for meta in json.loads(payload)['prompts']:
        for name,h in meta['layer_file_sha256'].items():
            file=folder/meta['id']/name
            b=file.read_bytes()
            assert sha256(b).hexdigest()==h
            with np.load(BytesIO(b)) as data:
                q,k,v,pos=(data[key] for key in ('q','k','v','query_positions'))
            assert pos.tolist()==meta['query_positions']
            for g in range(2):
                group={}
                for j,p in enumerate(pos.tolist()):
                    names=[meta['id'],int(name[6:8]),g,p]
                    Q,K,V=q[j,g*6:g*6+6],k[:p+1,g],v[:p+1,g]
                    checker=None
                    for kb in formats:
                        if j: extend(group[kb],Q,K,V)
                        else: group[kb]=Capture(file,kb,(Q,K,V,meta['prefill_length'],h))
                        a=group[kb]
                        if checker is None: checker=audit(a)
                        result=compare(a,steps,checker)
                        print(json.dumps(dict(id=names,**result),allow_nan=False),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',type=Path)
    ap.add_argument('id',choices=MANIFESTS)
    args=ap.parse_args()
    run(args.source,MANIFESTS[args.id])
