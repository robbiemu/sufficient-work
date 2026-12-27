"""Generate integer fixtures and independently verify the Lean executable."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys

C = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(C))
from bank import banks, query, dots, IDS, SUBSETS


def fixtures():
    # Full dot, squared norm and query energy share a scale. Prefix under test last.
    yield 'boundary', (16,16,1,1), [(1,1,0)]        # equality rejects
    yield 'boundary', (16,16,1,1), [(0,0,16)]       # zero visible length
    yield 'boundary', (16,16,1,1), [(1,1,-1)]       # omitted report
    yield 'boundary', (16,16,1,1), []               # no report
    yield 'boundary', (16,16,-1,1), [(-1,1,1)]     # signed maximum at limit
    yield 'boundary', (16,16,2,2), [(1,1,1)]       # positive alternative
    yield 'boundary', (16,16,0,2), [(1,1,1)]       # negative alternative
    yield 'boundary', (16,16,0,2), [(1,1,1),(0,2,0),(0,2,0)]
    yield 'boundary', (9,25,5,9), [(5,9,0)]         # a different strict comparison
    m=2**192
    for i in (-1,0,1):
        yield 'boundary', (16,16*m,m+i,m), [(m+i,m,0)]
    for group,task,name,layers,parts,full in banks():
        if name=='all':
            continue
        subset=SUBSETS[0]
        q=query(full,subset)
        a=dots(full,subset)
        p=[dots(g,subset) for g in parts]
        v=[q-query(g,subset) for g in parts]
        for i in IDS:
            yield group,(16,q,a[i],full[i][i]),[(p[j][i],g[i][i],v[j]) for j,g in enumerate(parts)]


def oracle(spec,prefixes):
    b,t,a,d=spec
    assert min(b,t,d)>0
    truth = a>0 and Fraction(a*a,d)>Fraction(t,b)
    reached=len(prefixes)
    paid=True
    for j,(e,f,v) in enumerate(prefixes):
        if v>=0:
            assert d>=f and (a-e)**2<=v*(d-f)
            if paid and f>0 and Fraction(max(0,e)**2,f)+v<=Fraction(t,b):
                assert not truth
                reached,paid=j+1,False
    return str(truth).lower(),str(paid).lower(),str(reached)


if __name__=='__main__':
    assert __debug__
    if sys.argv[1:]==['emit']:
        for group,spec,entries in fixtures():
            print(*spec,*(v for triple in entries for v in triple))
    else:
        assert sys.argv[1:]==['compare']
        totals=Counter()
        for (group,spec,entries),line in zip(fixtures(),sys.stdin,strict=True):
            expected=oracle(spec,entries)
            assert line.split()==list(expected)
            totals[group,'cases']+=1
            totals[group,'full']+=expected[1]=='true'
            totals[group,'above']+=expected[0]=='true'
            totals[group,'reports']+=int(expected[2])
            totals[group,'available']+=len(entries)
        for label in ('boundary','primary','extra','paired'):
            print(label,*(k+'='+str(totals[label,k]) for k in ('cases','full','above','reports','available')))
