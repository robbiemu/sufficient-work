"""Replay gates from preselection observations. Verify only after all decisions."""
import json
from data import X,sweep,all_data,metrics
import encoder
from rule import IDS, Pilot, top
from summary import cost, CHECKS

WIDTHS = (0,1,2,3,4,6,'exact')
TESTS = ('rank', 'hits', 'exact', 'decode', 'soft', 'hard', 'tight', 'both')


def pair_path(pilot,reply):
    # Directly buy a pair of possibly out-of-order endpoints.
    while len(pilot.done)<64:
        a = top(pilot.lo)
        i,j = a[15],max(a[16:],key=pilot.hi.__getitem__)
        if pilot.lo[i]>pilot.hi[j]:
            return sorted(a[:16]),pilot.done
        query = [k for k in (i,j) if k not in pilot.done]
        assert query
        for k in query:
            pilot.buy(k,reply)
    return None,pilot.done


def play(gram,visible,vv,width,payload,reply):
    def new():
        if width=='exact':
            return Pilot(gram,visible,vv,'fixed',payload)
        return encoder.Bins(gram,visible,vv,width,payload)
    trial = new().run(reply)
    trial['soft'],trial['hard'] = new().baseline(reply)
    guessed,steps = pair_path(new(),reply)
    return trial,guessed,steps


def verify(trial,guessed,steps,observed,truth):
    if trial['decoded'] is not None:
        assert trial['decoded']==truth
    if len(steps)<64:
        assert guessed==truth
    for k in ('soft','hard'):
        if trial[k] is not None:
            assert trial[k][1]==truth
    rank = observed['discord']<=504
    for k,j in trial['when'].items():
        if j is None:
            continue
        if k in ('both','rank'):
            assert rank
        if k in ('free','known','union','tight','both'):
            assert observed['passed']
        if k in ('hits','exact'):
            assert observed['hits'] >= (16 if k=='exact' else 12)


def run():
    prior = {(r['task'],r['tag'],r['name']):r for r in sweep.load(X/'gate/attempts.json')}
    for group,task,tag,name,layers,depth,part,full,old in all_data():
        n = sweep.TAGS[tag]
        gram = [row[:64] for row in part[:64]]
        visible = sweep.scores(part,n)
        vv = sweep.query(full,n)-sweep.query(part,n)
        def reply(i, previous):
            return (sum(full[i][64:64+n]),full[i][i]-gram[i][i],
                    [full[i][j]-gram[i][j] for j in previous])
        # Encoder can see every squared length. Trial gets only the chosen code.
        rr = [full[i][i]-gram[i][i] for i in IDS]
        trials = []
        for b in WIDTHS:
            payload = (rr if b=='exact' else [encoder.encode(gram[i][i],rr[i],b) for i in IDS])
            result = play(gram,visible,vv,b,payload,reply)
            trials.append((b,payload,*result))
        observed,truth = metrics(part,full,n,old)
        tables = {}
        for b,payload,t,guessed,steps in trials:
            verify(t,guessed,steps,observed,truth)
            if group=='paired' and b in (0,'exact'):
                prior_trial = prior[task,tag,name]['trials']['free' if b==0 else 'fixed']
                # The archived comparison also carries a post-hoc certificate price.
                assert json.loads(json.dumps(t))=={k:v for k,v in prior_trial.items() if k!='hindsight'}
            counts = {k:cost(t,k) for k in TESTS}
            tables[str(b)] = dict(costs=counts|dict(pair=len(steps)),path=t['path'],
                direct=t['direct_path'],pair=steps,witness=t['witness'],
                payload=None if b=='exact' else payload)
        yield dict(group=group,task=task,tag=tag,name=name,layers=layers,depth=depth,
                   trials=tables,**observed)


if __name__=='__main__':
    assert __debug__
    print(json.dumps(list(run()),sort_keys=True,separators=(',',':')))
