"""Check tc-head-reuse table cells and the partition bound on exact integer masses."""
from pathlib import Path
import hashlib,json,statistics
D=Path('artifacts/tc-decision-sprint')
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
if not __debug__:raise RuntimeError('assertions required')

from decimal import Decimal as DD
M=Path('drafts/tc-head-reuse.md')
print('draft',H(M))
R=lambda file:json.loads((D/file).read_text(),parse_float=DD)
units=0
seen=set()
for line_no,s in enumerate(M.read_text().splitlines(),start=1):
    if not (s.startswith('| Code') or s.startswith('| Prose')):continue
    row=[item.strip() for item in s.strip('|').split('|')]
    name,method,*content=row
    ranked=' ' in name
    side=name.split()[0].lower()
    if ranked:
        off=int(name.split()[1])
        data=R(f't-ranked-public_{side}-{off}.json')
        key='ranked_'+method
    else:
        data=R(f't-sign-final-public_{side}-4.json')
        key=method.lower().replace('partition','cached').replace(' ','_').replace('dense','dense_0')
    seen.add((name,key))
    rec=data['records'][key]
    md={j:statistics.median(r[j] for r in rec['samples_ms']) for j in rec['median_ms']}
    assert md==rec['median_ms']
    a=rec['ledger']
    if ranked:
        vals=[a['early_pairs'],a['early_rows'],a['single_block']['early_rows'],a['wide_rows'],a['resident_head_products'],a['all_head_products']]
    else:
        vals=[f"{a['early_accept']:,} / {a['early_reject']:,}",a['early_rows'],a['probes'],a['reread_probes'],a['wide_rows'],a['all_head_products']]
    expect=[f'{j:,}' if type(j)==int else j for j in vals]+[f'{md[j]/1000:.3f}' for j in ['total','resident']]
    units+=len(expect)
    assert content==expect,(line_no,name,key,content,expect)
print('cases',len(seen),'cells checked',units)

assert len(seen)==22 and units==176

from itertools import product
numbers=dict(cases=0,tests=0,accept=0,reject=0,abstain=0,loose=0)
for c,domain in ((3,(1,2,3)),(4,(1,2))):
    I=range(c)
    for px,qx in product(product(domain,repeat=c),repeat=2):
        zp,zq=sum(px),sum(qx)
        for y,t in product(I,repeat=2):
            if y==t:continue
            true=sum((px[i]-(y==i)*zp)*(qx[i]-(t==i)*zq) for i in I)
            q0=[q*(i!=t) for i,q in enumerate(qx)]
            Q=sum(q0)
            b=px[t]*Q+q0[y]*zp
            for jm in range(1<<c):
                if not jm&(1<<t):continue
                ids=[i for i in I if jm&(1<<i)]
                a=sum(px[i]*q0[i] for i in ids)
                left=a-b
                right=left+(zp-sum(px[i] for i in ids))*max((q0[i] for i in I if i not in ids),default=0)
                assert left<=true<=right
                numbers['cases']+=1
                numbers['loose']+=right>true
                for h in (-1,0,1):
                    numbers['tests']+=1
                    if h==0:early=False
                    elif a>b:early=h>0
                    elif right<0:early=h<0
                    else:
                        numbers['abstain']+=1
                        continue
                    assert early==(h*true>0)
                    numbers['accept' if early else 'reject']+=1
print(numbers)

assert numbers['tests']==126216

# Opposite-label and same-label compact reuse tests with signed cutoffs.
counts={k:0 for k in ('cases','positive','negative','ties','equal_labels','flat_bound','strictly_loose','accept','reject','abstain','comparisons','cutoff_ties')}
for c,base in [(3,(1,2,3)),(4,(1,2))]:
    I=range(c)
    for mass,nass in product(product(base,repeat=c),repeat=2):
        Z=sum(mass); W=sum(nass)
        den=Z*W
        for y,t in product(I,repeat=2):
            p=[u*(y!=j) for j,u in enumerate(mass)]
            q=[v*(t!=j) for j,v in enumerate(nass)]
            P=sum(p); Q=sum(q)
            true=sum((mass[j]-Z*(j==y))*(nass[j]-W*(j==t)) for j in I)
            B=p[t]*Q+q[y]*P
            for km in range(1<<c):
                if km&(1<<y):continue
                u=[p[i] for i in I if not km&(1<<i)]
                for jm in range(1<<c):
                    if not (jm&(1<<t)):continue
                    w=[q[i] for i in I if not jm&(1<<i)]
                    a=sum(p[i]*q[i] for i in I if jm&(1<<i))+sum(p[i]*q[i] for i in I if km&(1<<i) and not jm&(1<<i))+(y==t)*P*Q
                    upper=min(max(u,default=0)*sum(w),max(w,default=0)*sum(u))
                    left=a-B; right=a+upper-B
                    assert left<=true<=right
                    counts['cases']+=1
                    counts['positive']+=true>0; counts['negative']+=true<0;counts['ties']+=true==0
                    counts['equal_labels']+=y==t
                    counts['flat_bound']+=left==right
                    counts['strictly_loose']+=right>true
                    for h in (-1,0,1):
                        vmin=min(h*left,h*right)*8
                        vmax=max(h*left,h*right)*8
                        val=h*true*8
                        for cut in (-den,0,den):
                            counts['comparisons']+=1
                            counts['cutoff_ties']+=val==cut
                            if vmin>cut:
                                counts['accept']+=1
                                assert val>cut
                            elif vmax<=cut:
                                counts['reject']+=1
                                assert val<=cut
                            else:
                                counts['abstain']+=1
print(counts)

assert counts['cases']==367120 and counts['comparisons']==3304080
