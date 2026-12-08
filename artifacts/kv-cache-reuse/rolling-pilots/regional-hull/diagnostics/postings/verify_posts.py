#!/usr/bin/env python3
"""Check selected serialized polar streams against exact integer row caps."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import paid_polar as p
from continuum import CONFIG, decode, load, digest
from threshold_floor import LEVELS, dot_budget, thresholds

def exercise():
    rows=np.array([[2,0],[0,2],[1.5,1.5],[-2,-2]],dtype='f8')
    norm=np.linalg.norm(rows,axis=1)
    a=rows[:,0]+norm
    b=rows[:,1]+norm
    ids1=np.flatnonzero(a>=2.4)
    ids2=np.flatnonzero(b>=2.4)
    assert ids1.tolist()==[0,2] and ids2.tolist()==[1,2]
    assert np.intersect1d(ids1,ids2).tolist()==[2]
    assert np.flatnonzero(rows.sum(1)>=2.4).tolist()==[2]
    assert (set(np.flatnonzero(rows[:2,0]>=1.)) & set(np.flatnonzero(rows[:2,1]>=1.)))==set()

def audit_phase(pub,q,keys,m,off):
    r=p.Reader(pub,q,2)
    K=np.ldexp(decode(keys),p.K_SHIFT).astype('i8')
    floatk=np.ldexp(K.astype('f8'),-p.K_SHIFT)
    assert np.array_equal(floatk,decode(keys))
    Q=np.ldexp(q,p.Q_SHIFT).astype('i8')
    assert np.array_equal(np.ldexp(Q.astype('f8'),-p.Q_SHIFT),q)
    assert dot_budget(Q,K)<2**62
    dots=Q@K.T
    pivot=dots.max(1)
    cuts=thresholds(off,pivot,{0:0,1:4+np.array(LEVELS[off])/4,18:18})
    audited=0
    digest_out=hashlib.sha256()
    for h,plans in enumerate(r.plans):
        assert len(plans)==2
        B=pub.basis[h].astype('i8')
        assert dot_budget(B,K[:m])<2**53
        X=(K[:m].astype('f8')@B.T.astype('f8')).astype('i8')-pub.center[h].astype('i8')*p.CTR_UNIT
        exact_sum_squares=np.sum(X.astype(object)**2,axis=1)
        coeff=p.signed_solve(B,q[h:h+1])[0]
        native_resid=Q[h]-coeff@B
        signed_resid=native_resid@K[:m].T
        for index,alpha,base in plans:
            assert alpha>0
            head,anchor,radius=np.unravel_index(index,(p.H,p.A_COUNT,len(p.RADII)))
            assert head==h
            A=pub.anchors[h,anchor].astype('i8')
            assert dot_budget(A[None],X)<2**53
            ax=(A.astype('f8')@X.T.astype('f8')).astype('i8')
            rho=int(p.RADII[radius])
            norm=sum(((int(a)<<(p.ALPHA_SHIFT+p.A_SHIFT-p.W_SHIFT))-alpha*int(b))**2
                     for a,b in zip(coeff,A,strict=True))
            assert norm*256<=(alpha*rho*(1<<p.A_SHIFT))**2
            assert (base-signed_resid>=int(coeff@pub.center[h].astype('i8'))*p.CTR_UNIT).all()
            for start,size in r.ranges:
                selected=pub.runs[start][index]
                z=selected['z'].astype('i8')
                ids=selected['id'].astype('i8')
                assert np.array_equal(np.sort(ids),np.arange(start,start+size))
                assert (z[:-1]>=z[1:]).all()
                ties=z[:-1]==z[1:]
                assert (ids[:-1][ties]<ids[1:][ties]).all()
                slack=(z<<(p.K_SHIFT+p.B_SHIFT+p.A_SHIFT-p.POST_SHIFT))-ax[ids]
                assert (slack>=0).all()
                assert ((slack.astype(object)**2)>=((rho<<(p.A_SHIFT-4))**2)*exact_sum_squares[ids]).all()
                caps=base+p.POST_UNIT*alpha*z.astype(object)
                assert (caps>=dots[h,ids]).all()
                audited+=size
                digest_out.update(selected.tobytes())
        for _,cut in cuts.items():
            selected=r.search(h,cut[0,h])
            true=np.flatnonzero(dots[h,:m]>=cut[1,h])
            assert not len(np.setdiff1d(true,selected,assume_unique=True))
    return dict(checked_selected_post_entries=audited,checked_byte_sha256=digest_out.hexdigest(),
                true_pivots=dots.argmax(1).tolist(),pool=m)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    exercise()
    source,freq,canon=load()
    with np.load(source,allow_pickle=False) as f:
        q=decode(f['q'][[0,383],:4])
        keys=f['k'][:,0]
    cold=65024
    training=decode(keys[:cold])
    out=[]
    for i,off in enumerate((0,383)):
        n=p.PHASES[i]+1
        m=(n-64)//128*128
        pub=p.Publication(p.fit(canon,freq,training,p.PHASES[i]))
        pub.advance(keys[:cold])
        for j in range(cold,m,128):
            pub.advance(keys[j:j+128])
        if off:
            for rr,size in ((cold,256),(cold+256,128)):
                assert np.array_equal(pub.runs[rr],pub.encode(np.ldexp(decode(keys[rr:rr+size]),p.K_SHIFT).astype('i8'),rr))
        r=audit_phase(pub,q[i],keys[:n],m,off)
        out.append(dict(offset=off,**r))
        print(off,r,flush=True)
    with args.out.open('x') as f:
        json.dump(dict(archive_sha256=digest(source),config_sha256=digest(CONFIG),results=out),f,indent=2,sort_keys=True)
        f.write('\n')

if __name__=='__main__':
    main()

