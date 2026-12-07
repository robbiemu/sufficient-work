"""Independently enclose the score-difference span in exact dyadic arithmetic."""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import numpy as np


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def integer_array(words):
    exponent=((words>>7)&255).astype('i4')
    frac=(words&127).astype('i4')
    magnitude=np.where(exponent==0,frac,128+frac)
    shift=np.maximum(exponent-1,0)
    minimum=int(shift[magnitude>0].min(initial=254))
    eps=max(0,minimum)
    if int((shift[magnitude>0]-eps).max(initial=0))<=54:
        integral=magnitude.astype('i8') << np.maximum(0,shift-eps)
    else:
        integral=magnitude.astype(object) << np.maximum(0,shift-eps)
    return np.where((words&0x8000)!=0,-integral,integral),eps-133


def enclosure(raw,power):
    n=Fraction(int(raw))
    n=n*(1<<power) if power>=0 else n/(1<<(-power))
    z=float(n)/math.sqrt(128)
    lo=hi=z
    while 128*Fraction.from_float(lo)**2>n*n:lo=math.nextafter(lo,-math.inf)
    while 128*Fraction.from_float(hi)**2<n*n:hi=math.nextafter(hi,math.inf)
    return lo,hi


def main():
    ap=argparse.ArgumentParser()
    for x in ['captures','manifest','reference','out']:ap.add_argument(x,type=Path)
    a=ap.parse_args();man=json.loads(a.manifest.read_bytes());d=json.loads(gzip.decompress(a.reference.read_bytes()))
    assert d['manifest_sha256']==sha(a.manifest)
    ref={(x['prompt'],x['group'],*x['offsets']):x for x in d['rows']}
    out=[]
    for p in man['prompts']:
        path=a.captures/p['id']/'layer_00.npz';assert sha(path)==p['layer_file_sha256'][path.name]
        tok=np.load(a.captures/p['id']/'token_ids.npy',allow_pickle=False)
        assert hashlib.sha256(tok.astype('<u4').tobytes()).hexdigest()==p['token_ids_sha256_le_u32']
        pos=p['query_positions']
        with np.load(path,allow_pickle=False) as cap:
            assert cap['query_positions'].tolist()==pos
            qs,ks=cap['q'],cap['k']
        for g in range(2):
            qq,qe=integer_array(qs[:,6*g:6*g+6]);kk,ke=integer_array(ks[:,g])
            if 4*128*int(np.abs(qq).max())*int(np.abs(kk).max()) >= 2**63:
                qq=qq.astype(object);kk=kk.astype(object)
            for j,aft in enumerate(pos):
                for i,bef in enumerate(pos[:j]):
                    if tok[aft]!=tok[bef]:continue
                    lags=np.arange(bef+1)
                    ib=bef-lags;ia=aft-lags
                    keep=tok[ib]==tok[ia];ib=ib[keep];ia=ia[keep]
                    seen=(qq[j]@kk[ia].T)-(qq[i]@kk[ib].T)
                    widths=seen.max(1)-seen.min(1)
                    low,high=enclosure(max(widths),qe+ke-2)
                    old=ref[p['id'],g,i,j]
                    assert len(ia)==old['matching_lags'] and int(tok[bef])==old['token']
                    assert max(abs(old['best_uniform_two_query_error']-low),abs(old['best_uniform_two_query_error']-high))<2.e-12
                    for val,w in zip(widths,old['span']):
                        x,y=enclosure(val,qe+ke)
                        assert max(abs(w-x),abs(w-y))<1.e-11
                    out.append({'workload':p['workload'],'prompt':p['id'],'group':g,'offsets':[i,j],
                                'matched_lags':len(ia),'low':low,'high':high})
    assert len(out)==len(ref)
    by={}
    for w in ('pg19','ruler'):
        items=[r for r in out if r['workload']==w]
        i=(95*len(items)-1)//100
        by[w]={'pairs':len(items),'rank':i+1,
               'p95':[sorted(r[k] for r in items)[i] for k in ('low','high')],
               'minimum_lower':min(r['low'] for r in items),
               'exceed_point_zero_five':sum(r['low']>.05 for r in items)}
    a.out.write_text(json.dumps({'sha256':{'source':sha(Path(__file__)),'reference':sha(a.reference)},
                                 'summary':by,'rows':out},separators=(',',':'))+'\n')


if __name__=='__main__':main()
