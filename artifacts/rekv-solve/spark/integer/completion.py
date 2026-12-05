"""Post-hoc, checked F32 all-exact completion and independent packed baselines.

Run from repository root, e.g.
python -B /tmp/int-rekv/completion.py expanded
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

import integer_oracle as core
import panel_oracle as panels
import dyad

sys.path.insert(1,str(Path.cwd()/'scripts'))
import replay_kv_progressive_key_mass as pack

A=pack.align

def packed(x):
    costs=[]
    for first in (False,True):
        cache=pack.Cache(adaptive=True,first_dictionary=first)
        cache.append(x)
        assert np.array_equal(pack.unpack(cache),x)
        costs.append(pack.Reader(cache).exact_bytes)
    return costs

def bill(a,changes,picks,complete):
    # Optimistic shared logical accesses. The initial and final passes
    # touch the complete accumulator. Ranking/stopping only reads its five
    # scalar columns and flags. Raw replacement overwrites in place.
    T=a.tiles
    packed=A(a.key_high.nbytes)*2 + A(a.km.nbytes)*4
    rawtail=(a.rows-a.end)*512
    metadata=10*A(16*T)+128
    scalar=5*A(6*T*4)
    vector=6*T*512
    flags=A(T*4)
    checkpoint=scalar+flags
    stages=picks+1
    io=2*1536
    raw=changes*65536+rawtail
    replacement=(6*512+6*20+4)*changes
    # An isolated in-place update additionally rereads 10 shape words
    # per page. The blind upper bound uses one 128B line per field even
    # though the exact branch only needs fields 1,2,3.
    rawmeta=128*10*changes
    state=2*(scalar+vector)+flags+checkpoint*stages+replacement
    logical=packed+raw+metadata+rawmeta+state+io
    # Conservative line billing on isolated in-place scalar writes:
    # one line for each of the 30 head-field cells and the flag.
    line=logical+(128*31-124)*changes
    # Deliberately no reuse across CTA heads for exact operands or ranks,
    # nor across 16 output blocks for the pivot and mass arrays.
    repeated=line+5*raw+5*checkpoint*stages+15*2*A(6*T*4)+(T+changes)*1536
    return dict(packed=packed,raw_tail=rawtail,header=metadata,exact=65536*changes,
                extra_header=rawmeta,state=state,query_output=io,logical=logical,
                line_padded=line,no_reuse_stress=repeated)

def one(a,checker):
    state,fc=core.initial(a,True)
    invalid=np.flatnonzero(~(np.isfinite(state.aa)&np.isfinite(state.bb)).all(0))
    unresolved=[int(t) for t in invalid if t<a.sealed_tiles]
    rec={}
    memo={}
    def restore(p,t):
        if t not in memo:memo[t]=core.raw(a,t,True)
        for x,y in zip(p,memo[t]):x[:,t]=y
    for limit in (16,32):
        p=core.copy(state)
        st=core.summary(a,p,True)
        picked=[]
        while len(picked)<limit and not np.all(st[1]<=core.PASS):
            unsupported=[t for t in unresolved if t not in picked]
            if unsupported:
                t=unsupported[0]
            else:
                rank=core.priority(a,p,st,'feedback',fc)
                rank[picked]=-np.inf
                t=int(rank.argmax())
            picked.append(t)
            restore(p,t)
            st=core.summary(a,p,True)
        capped=float(max(st[1]))
        remaining=[]
        if not np.all(st[1]<=core.PASS):
            remaining=[t for t in range(a.sealed_tiles) if t not in picked]
            for t in remaining:restore(p,t)
            st=core.summary(a,p,True)
        upper=checker({'out':st[0]})['out']
        assert np.all(st[1]<=core.PASS) and np.all(upper<=st[1])
        out=core.common.bf16_words(st[0]).astype('<u2')
        rec[limit]=dict(opens=picked,completion_tiles=len(remaining),
                        pressure_at_cap=capped,pressure=float(max(st[1])),
                        directed_dense_error=float(max(upper)),
                        sha256_output=hashlib.sha256(out.tobytes()).hexdigest(),
                        billed=bill(a,len(picked)+len(remaining),len(picked),bool(remaining)))
    return dict(initial_unsupported=invalid.tolist(),limits=rec)

def run(name, folder):
    payload=(folder/'manifest.json').read_bytes()
    assert hashlib.sha256(payload).hexdigest()==panels.MANIFESTS[name]
    for meta in json.loads(payload)['prompts']:
        for leaf,h in meta['layer_file_sha256'].items():
            file=folder/meta['id']/leaf
            assert hashlib.sha256(file.read_bytes()).hexdigest()==h
            with np.load(file) as d:
                q,k,v,pos=(d[key] for key in ('q','k','v','query_positions'))
            N=meta['prefill_length']
            assert pos.tolist()==meta['query_positions']
            for g in range(2):
                c,d=packed(k[:N,g]),packed(v[:N,g])
                groups={}
                for j,p in enumerate(pos.tolist()):
                    ident=[meta['id'],int(leaf[6:8]),g,p]
                    Q,K,V=q[j,g*6:g*6+6],k[:p+1,g],v[:p+1,g]
                    result={}
                    for kind,codec in (('affine',dyad.affine),('dyad',dyad.codec)):
                        core.codec=codec
                        if j:panels.extend(groups[kind],Q,K,V)
                        else:groups[kind]=core.Capture(file,10,(Q,K,V,N,h))
                        a=groups[kind]
                        if kind=='affine':checker=panels.audit(a)
                        result[kind]=one(a,checker)
                    suffix=(p+1-N)*512
                    print(json.dumps(dict(id=ident,input_sha256=h,dense=(p+1)*512,
                        packed_fixed=c[0]+d[0]+suffix,packed_first=c[1]+d[1]+suffix,
                        packed_best=min(c)+min(d)+suffix,results=result),allow_nan=False),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('panel',choices=panels.MANIFESTS)
    ap.add_argument('captures',type=Path)
    args=ap.parse_args()
    run(args.panel,args.captures)
