"""Saved Pythia Gram panels only. No model, external data or new sampling."""
from pathlib import Path
import sys

X = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(X/'gate'), str(X/'omission')]
import sweep

EXTRA = tuple((tag, k+'0') for tag in ('70','160') for k in ('common','quartz','wiki','program'))
PRIMARY = tuple(f'{name}{j}-{loss}' for name in ('challenge','easy','hellaswag','openbook')
                for j in range(8) for loss in ('letter','text'))


def additional():
    for family in ('primary','70','160'):
        logs = sweep.load(sweep.SEL/'results'/('energy-'+family+'.json'))['rows']
        tasks = PRIMARY if family=='primary' else [k for m,k in EXTRA if m==family]
        assert len(tasks) in (64,4)
        for k in tasks:
            if family=='primary':
                source = sweep.SEL/'grams'/(k+'.json.gz')
                raw = sweep.load(source)
                assert raw['key']+'-'+raw['loss'] == k
            else:
                source = sweep.SEL/'transfer'/(family+'-'+k+'.json.gz')
                raw = sweep.load(source)
                assert raw['key']==k and raw['model']==family
            assert raw['ids']==list(range(68))
            layers = 12 if family=='160' else 6
            assert raw['groups']==['head','embedding','final']+[
                a+str(i) for i in range(layers) for a in ('attn','mlp')]
            parts = [sweep.unpack(g) for g in raw['grams']]
            assert len(parts)==3+2*layers
            full = sweep.combine([(1,g) for g in parts])
            for tag,n in sweep.TAGS.items():
                old = logs[tag][k]
                choice = old['methods']['chosen']
                energy = [sweep.query(g,n) for g in parts]
                assert min(energy)>=0 and sum(energy)>0
                used = [0]
                for d in range(layers):
                    if 10*sum(energy[j] for j in used)>=9*sum(energy):
                        break
                    if not d:
                        used.append(2)
                    used.extend([len(parts)-1-2*d,len(parts)-2-2*d])
                else:
                    raise AssertionError('direct routed panel requires separate accounting')
                assert choice['pre'] is None and d==old['info']['selected_depth']
                part = sweep.combine([(1,parts[i]) for i in used])
                label = k if family=='primary' else family+'-'+k
                prior = dict(first=choice['selected'],reference=choice['reference'],**choice['target'])
                yield ('primary' if family=='primary' else 'extra',label,tag,'suffix',layers,
                       d,part,full,prior)


def all_data():
    report = sweep.load(sweep.REPORT)
    for task in sweep.TASKS:
        panel = sweep.Panel(task,report)
        for tag in sweep.TAGS:
            for name,depth,part,old in sweep.masks(panel,tag):
                if name=='head':
                    continue
                assert part is not panel.full
                yield 'paired',task,tag,name,len(panel.layers),depth,part,panel.full,old
    yield from additional()


def metrics(part,full,n,old):
    a,b = sweep.order(part,n),sweep.order(full,n)
    discord, hits, cos, raw = sweep.compare(a,b,full)
    assert a[:16]==old['first'] and b[:16]==old['reference']
    assert discord==old['m'] and hits==old['overlap']
    for y,key in [(cos,'cos'),(raw,'raw')]:
        assert sweep.isclose(y,old[key],abs_tol=2e-12,rel_tol=2e-12)
        assert (y>=.8)==(old[key]>=.8)
    return dict(discord=discord,hits=hits,passed=cos>=.8),sorted(b[:16])


def verify_splits():
    from positive import positive
    seen = set()
    total = 0
    for group,task,tag,name,layers,d,part,full,old in additional():
        n = sweep.TAGS[tag]
        metrics(part,full,n,old)
        total += 1
        key = task,d
        if key not in seen:
            positive(part)
            positive(sweep.combine([(1,full),(-1,part)]))
            seen.add(key)
    print(total,'additional requests with matching scores, sets and targets')
    print(2*len(seen),'positive Gram blocks by task, depth and role')


if __name__=='__main__':
    assert __debug__
    verify_splits()
