"""Check whether all six codes of the radius plane can share one 16-bit word."""
import argparse
from pathlib import Path
import json

import numpy as np
from directed import encode_up, up, decode
from distortion import value_radius
from compact import groups

def beta_value(i):
    return np.ldexp((257+(i&255)).astype(float),(i>>8).astype(int)-12)

def unpack(aa,payload):
    code=np.frombuffer(payload,'<u2')
    beta=beta_value(code&1023)
    raw=encode_up(up(aa*beta)).astype(int)
    bits=np.arange(10,16)[:,None]
    return (raw-((code[None,:]>>bits)&1)).astype('u2')

def pack(aa,beta):
    orig=encode_up(up(aa*beta))
    i=np.searchsorted(beta_value(np.arange(1024)),beta)
    assert np.all(i<1024)
    raw=encode_up(up(aa*beta_value(i)))
    delta=raw.astype(int)-orig.astype(int)
    if not np.all((delta>=0)&(delta<=1)):
        return None
    code=i+np.sum(delta<<np.arange(10,16)[:,None],axis=0)
    blob=code.astype('<u2').tobytes()
    assert np.array_equal(orig,unpack(aa,blob))
    return blob

def verify(d):
    beta=np.minimum(1.,up(up(value_radius(d.cache)/d.vhi)*.5))
    blob=pack(d.coeff[1],beta)
    return len(blob) if blob is not None else 12*d.p

def charges(row,plane):
    """Traffic if a header-scale reload or packed exact distortion code is used."""
    assert row['distortion']=='radius'
    p=row['pages']
    assert plane in ('radius',2,12)
    bill={}
    for mode,m in row['methods'].items():
        visits=p+(p//2 if m['rankings']==2 else 0)+m['opened']
        original=m['bytes']
        if plane=='radius':
            bill[mode]=original-12*p-4*visits
        else:
            # One mode-tag write and read if packed encoding has a fallback.
            bill[mode]=original-(12-plane)*(p+visits)+2
    return bill

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fresh',type=Path)
    p.add_argument('--heldout',type=Path)
    p.add_argument('--artifacts',type=Path,default=Path('artifacts'))
    p.set_defaults(panel='fresh',limit_streams=None,early=False,audit=False,codec=False,variant=['a35'])
    args=p.parse_args()
    for identity,d,variant in groups(args):
        size=verify(d)
        print(json.dumps(dict(**identity,bytes_per_page=size//d.p)),flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('verification requires assertions')
    main()
