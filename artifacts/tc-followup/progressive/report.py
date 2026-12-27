"""Reassemble charges from the 64-bit active masks at every prefix."""
from collections import Counter
from pathlib import Path
import gzip
import json
from strict import X
from intervals import THRESHOLDS


def route(row,l,method,t):
    needs=[s.bit_count() for s in (row[method] if method in ('menu','local') else row['plain'][t])]
    before=row['eligible'][t]
    if method=='full':
        depths=[]
    elif method in ('local','menu'):
        depths=list(range(l))
    elif method=='90%':
        depths=[row['d90']]
    elif method=='first':
        depths=[before] if before<l else []
    elif method=='half':
        depths=list(range(before,l//2+1))
    elif method=='best':
        d=min(range(l+1),key=lambda j:64*l if j==l else 64*j+l*needs[j])
        depths=[] if d==l else [d]
    else:
        assert method=='scan'
        depths=list(range(before,l))
    last=-1
    open_=64
    partial=repeat=checks=0
    for j in depths:
        assert j>last
        repeat+=open_*j
        checks+=open_
        partial+=(open_-needs[j])*j
        open_=needs[j]
        last=j
    return Counter(direct=64*l,early=open_<64,complete=open_==0,rows=64,full=open_,
                   resume=partial+open_*l,restart=repeat+open_*l,checks=checks,
                   full_calls=64 if not depths else 0,
                   zero=(64-needs[0] if 0 in depths else 0))


def collect(group,ids,method,t,cold=False):
    bill=Counter()
    for z in group:
        l=z['layers']
        for j in ids:
            policy='full' if cold and j==ids[0] else method
            c=route(z['batch'][j],l,policy,t)
            bill.update(c)
            bill['queries']+=l*(1 if j<4 else 2 if j<10 else 3 if j<14 else 4)
    return bill


def summary(all_groups):
    assert len(all_groups)==104
    for g in ('primary','extra','paired'):
        group=[z for z in all_groups if z['group']==g]
        for subset in ((0,),(14,),(0,14),tuple(range(15))):
            full=collect(group,subset,'full',0)
            print(g, 'view',subset[0] if len(subset)==1 else 'first+mean' if len(subset)==2 else 'all15',
                  'requests',len(group)*len(subset),'rows',full['rows'],'direct blocks',full['direct'],
                  'query blocks',full['queries'])
            print('  t*4, test, early panels, all settled, exits at head, full rows, resumed, restarted, checks')
            for t,h in enumerate(THRESHOLDS):
                methods=['90%','first','best','half','scan']+(['local','menu'] if t==0 else [])
                for name in methods:
                    def show(v,policy):
                        print(' ',h,policy,*(v[k] for k in ('early','complete','zero','full',
                                                           'resume','restart','checks')))
                    show(collect(group,subset,name,t),name)
                    if name in ('local','menu') and len(subset)>1:
                        show(collect(group,subset,name,t,True),name+'-cold')


if __name__=='__main__':
    assert __debug__
    summary(json.loads(gzip.decompress(Path(__file__).with_name('paths.json.gz').read_bytes())))
