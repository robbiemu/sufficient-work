"""Post-hoc seal-only ablation. No query or tolerance enters this choice."""
import argparse
from pathlib import Path
import numpy as np
import integer_oracle as orig
from panel_oracle import run,MANIFESTS

affine = orig.codec

def codec(x,bits):
    best = list(affine(x,bits))
    if bits<9:
        return best
    mu,s = (y.copy() for y in best[:2])
    half=2**(bits-1)
    d = np.exp2(np.ceil(np.log2(np.maximum(2.**-34,s))))
    err = np.square(x-best[-1]).sum(1)
    for h in [d,np.maximum(d*.5,2.**-34)]:
        m = orig.common.round_bf16(np.round(mu/h)*h)
        c = np.clip(np.rint((x-m[:,None,:])/h[:,None,:]),-half,half-1).astype(np.int16)
        y = m[:,None,:]+h[:,None,:]*c
        e = np.square(x-y).sum(1)
        pick = (e<err) & (abs(m)<=2.**16) & (half*h<=2.**17)
        best = [np.where(pick if a.ndim==2 else pick[:,None,:],a,b)
                for a,b in zip([m,h,c,y],best)]
        err = np.where(pick,e,err)
    return best

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('panel',choices=MANIFESTS)
    args=ap.parse_args()
    orig.codec=codec
    run(Path('/private/tmp/rekv-heldout-'+args.panel),MANIFESTS[args.panel],16,(10,))
