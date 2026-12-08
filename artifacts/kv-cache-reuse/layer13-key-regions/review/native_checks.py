"""Compare complete native representative replays and the forced exact-key path."""
import json
from pathlib import Path
import sys


def check(packet, replays):
    def read(file):
        return json.loads(file.read_bytes())

    cases=[('native-src','mass-full','pg19-test-10146-16384'),
           ('native-transfer','mass-transfer','ruler-niah_multikey_1-seed-41-24576'),
           ('native-stream','stream-transfer','ruler-niah_multikey_1-seed-41-24576')]
    result={}
    for mode,archive,name in cases:
        metadata=read(replays/mode/'run.json')
        assert not metadata['trust_archive'] and metadata['cases']==[name]
        current=read(replays/mode/(name+'.json'))
        before=read(packet/archive/(name+'.json'))
        assert current['baseline_replayed'] and current['source']==before['source']
        assert len(current['rows'])==len(before['rows'])
        for x,y in zip(current['rows'],before['rows'],strict=True):
            assert (x['offset'],x['group'],x['phase'],x['paid'])==(y['offset'],y['group'],y['phase'],y['paid'])
        warm=[r['paid'] for r in current['rows'] if r['group']==1 and r['phase']=='warm']
        result[mode]=dict(case=name,identical_paid_group_receipts=len(current['rows']),warm_group1=len(warm),
                          maximum_ordinary=max(max(w['missed_mass_upper']) for w in warm))
    name='pg19-test-5962-16384'
    policy=read(replays/'real-guard/run.json')
    assert not policy['trust_archive'] and policy['mass_limit']==0 and policy['cases']==[name]
    forced=read(replays/'real-guard'/(name+'.json'))
    warm=[r for r in forced['rows'] if r['group']==1 and r['phase']=='warm']
    assert [r['offset'] for r in warm]==[1,2]
    result['forced_native_exact_key']=[]
    for r in warm:
        a=r['paid']
        assert max(a['attempt_missed_mass_upper'])>0 and not any(a['missed_mass_upper'])
        assert a['closed_pages']==0 and a['mass_reopened_pages']==16
        assert r['static_key_bytes']==a['bill']['key_read'] and a['observed_max']<=a['bound_max']<=.05
        result['forced_native_exact_key'].append(dict(case=name,offset=r['offset'],reopens=a['mass_reopened_pages'],
             candidate_maximum_ordinary=max(a['attempt_missed_mass_upper']),returned_maximum_ordinary=0,
             exact_key_bytes=a['bill']['key_read'],output_bound=a['bound_max']))
    return result


if __name__=='__main__':
    packet,replays,output=map(Path,sys.argv[1:])
    result=check(packet,replays)
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
