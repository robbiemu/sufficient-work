"""Build only synthetic controls. The source path supplies the existing recipe."""
import sys,struct,hashlib,json
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/"rekv-differential"))
import batched
import numpy as np
rng=np.random.default_rng(84123)
def trial(name,n=16,active=2,dom=False):
    ids=rng.choice(2048,n,replace=False)
    A=rng.uniform(.00004,.0012,(6,n))
    B=rng.uniform(.0002,.0015,(6,n))
    z=rng.uniform(.8,1.3,6)
    dis=rng.uniform(.1,.4,6)
    V=1.3
    heads=np.array([0,4])
    pr=np.full(6,.026)
    near=pr-.05
    near[heads]=[.004,.0012]
    if active==6:
        near[1]=.0027
        pr=.05+rng.uniform(.001,.0042,6)
    else:
        pr[heads[:active]]=[.054,.0524][:active]
    if dom:
        z[:]=1
        V=1
        A*=.2;B*=.2
        A[heads,0]=[.0007,.0004];B[heads,0]=[.0002,.0004]
        A[heads,1]=[.0004,.0007];B[heads,1]=[.0004,.0002]
        dis[heads]=.125
        pr[heads]=[.05034,.050340000000001]
    if name=='insufficient':pr[heads]=[.080,.092]
    g=(A+B*dis[:,None])/(V*z[:,None])
    buf=batched.encode(ids,g,A,B,near)
    idx,scores=batched.decode(buf,z,dis,V)
    cover=batched.cover(scores,pr-.05)
    order=batched.order(idx,scores,pr-.05)
    sel=np.argsort(-near)[:2]
    state=np.r_[pr,z[sel],dis[sel],V]
    expected=list(map(int,order))+[0xffffffff]*(16-n)
    fixed=list(map(int,ids))+[0xffffffff]*(16-n)
    snap=struct.pack('<11d',*state)
    proof=dict(name=name,n=n,active=active,cover=len(cover),fixed=fixed,live=expected,packed_hex=buf.hex(),snapshot=state.tolist())
    return buf+snap+struct.pack('<32I',*fixed,*expected),proof
trials=[trial("two_head"),trial("near_tie",dom=True),trial("six_head",active=6),trial("one_head",active=1),trial("insufficient"),trial("partial",n=11)]
trials.extend(trial("draw_%d"%k,17-k%3-1,[2,6,1][k%3]) for k in range(18))
data=b''.join(a for a,r in trials)
(root/'synthetic.bin').write_bytes(data)
(root/'synthetic.json').write_text(json.dumps(dict(sha256=hashlib.sha256(data).hexdigest(),recipe=hashlib.sha256(Path(batched.__file__).read_bytes()).hexdigest(),trials=[r for a,r in trials]),indent=2)+'\n')
