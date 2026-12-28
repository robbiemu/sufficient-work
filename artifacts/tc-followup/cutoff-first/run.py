"""One retained request at a time. Standard library only."""
import gzip
import json
import sys
from bank import X, SUBSETS, BOTH, banks, choices, dots, sweep, IDS
from intervals import WIDTHS, THRESHOLDS, columns, masks, key

ALL=(1<<64)-1


def reports():
    tested=sweep.load(X/'angle-bits/outcomes.json')
    seen={(r['group'],r['task'],r['name'],r['tag']):r for r in tested}
    for group,task,name,layers,parts,full in banks():
        words=columns(parts,full)
        rows=[]
        for j,(subset,d,q,vv) in enumerate(choices(name,parts,full)):
            assert d is not None
            if j in BOTH:
                prior=seen[group,task,name,'single' if j==0 else 'average']
                assert (d if name=='suffix' else None)==prior['depth']
                assert all(words[b][d]==prior['trials'][str(b)]['payload']
                           for b in WIDTHS if b!='exact')
            part=parts[d]
            a=dots(part,subset)
            cert=[masks(part,a,q,vv,b,words[b][d]) for b in WIDTHS]
            # Full information enters only once all gate decisions are frozen.
            score=dots(full,subset)
            truth=[]
            for k,t in enumerate(THRESHOLDS):
                ref=sum(1<<i for i in IDS if key(score[i])>t*abs(t)*q*full[i][i])
                truth.append(ref)
                for yes,amb in cert:
                    assert not yes[k]&amb[k]
                    assert yes[k] | (amb[k]&ref) == ref
                assert all(not b[k]&~a0[k] for (_,a0),(_,b) in zip(cert,cert[1:]))
            rows.append(dict(d=d if name=='suffix' else layers,truth=truth,
                             amb=[v for y,v in cert]))
        assert len(rows)==len(SUBSETS)
        yield dict(group=group,task=task,name=name,layers=layers,rows=rows)


if __name__=='__main__':
    assert __debug__
    raw=json.dumps(dict(widths=WIDTHS,thresholds=THRESHOLDS,subsets=SUBSETS,banks=list(reports())),
                   separators=(',',':'),sort_keys=True).encode()
    if '--raw' in sys.argv:
        sys.stdout.buffer.write(raw)
    else:
        sys.stdout.buffer.write(gzip.compress(raw,mtime=0))
