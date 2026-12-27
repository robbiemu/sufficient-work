"""Strict per-row counts and frozen repeated-request block charges."""
from collections import Counter
import gzip
import json
from pathlib import Path
from bank import SUBSETS,BOTH
from intervals import WIDTHS,THRESHOLDS
from run import ALL

GROUPS = (('primary','suffix'),('extra','suffix'),('paired','suffix'),('paired','all'))


def load():
    z=json.loads(gzip.decompress(Path(__file__).with_name('masks.json.gz').read_bytes()))
    assert z['widths']==list(WIDTHS) and z['thresholds']==list(THRESHOLDS)
    assert [tuple(j) for j in z['subsets']]==list(SUBSETS)
    return z['banks']


def charge(banks,which,b,t,policy):
    assert policy in ('warm','cold','lazy')
    out=Counter()
    for bank in banks:
        l=bank['layers']
        known=ALL if policy=='warm' else 0
        for step,id_ in enumerate(which):
            r=bank['rows'][id_]
            d=r['d']
            flags=r['truth'][t]
            out.update(requests=1,candidates=64,direct=64*l,query=len(SUBSETS[id_])*l,
                       positives=flags.bit_count())
            if policy=='cold' and not step:
                # Score directly and retain the complete menu at this checkpoint.
                fallback=ALL
                known=ALL
                out.update(acquisition=64)
            else:
                richer=r['amb'][b][t]
                poorer=r['amb'][0][t]
                fallback=(richer & known)|(poorer & ~known)
                assert richer & ~poorer == 0
                if policy=='lazy':
                    out['acquisition']+=(fallback & ~known).bit_count()
                known|=fallback
                out.update(projection_rows=64,projection=64*d,repeat=d*fallback.bit_count())
            n=fallback.bit_count()
            out.update(probes=n,full=n*l,saved=64-n,yes=(flags & ~fallback).bit_count(),
                       no=(ALL & ~(flags | fallback)).bit_count(),all=(n==0),early=(n<64))
        out['cached']+=known.bit_count()
    out['restart']=out['projection']+out['full']
    out['resume']=out['restart']-out['repeat']
    assert out['yes']+out['no']==out['saved']==out['candidates']-out['probes']
    return out


def print_report(z):
    for group,name in GROUPS:
        banks=[r for r in z if r['group']==group and r['name']==name]
        print(group,name,len(banks),'panels')
        for j in BOTH:
            print('query',j,'threshold x 4, positives, then bits/early/complete/cert_yes/cert_no/probes')
            for k,t in enumerate(THRESHOLDS):
                a=[charge(banks,[j],b,k,'warm') for b in range(len(WIDTHS))]
                print(' ',t, a[0]['positives'],' '.join('%s/%d/%d/%d/%d/%d'%(
                    w,v['early'],v['all'],v['yes'],v['no'],v['probes']) for w,v in zip(WIDTHS,a)))
        print('quarter. calls bits start | direct rows, positives, yes, no, full, acquired, projected rows'
              ' | direct blocks, projected, full, restart, resume, query')
        for which in ((0,),BOTH,tuple(range(15))):
            for b,width in enumerate(WIDTHS):
                for policy in (('warm',) if len(which)==1 or b==0 else ('warm','cold','lazy')):
                    c=charge(banks,which,b,0,policy)
                    print(len(which),width,policy,'|',*(c[k] for k in ('candidates','positives','yes',
                        'no','probes','acquisition','projection_rows')),'|',*(c[k] for k in ('direct',
                        'projection','full','restart','resume','query')))


if __name__=='__main__':
    assert __debug__
    print_report(load())
