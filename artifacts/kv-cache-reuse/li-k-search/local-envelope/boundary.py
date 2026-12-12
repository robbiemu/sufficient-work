"""The optional value-norm gate needs a full-row mass fallback at zero lower energy."""
import json
import numpy as np

from adaptive_closure import audit_result,dense_audits,execute
from closure import low_grid_words,truncate_head
from geometry import integers,native_grid
from packing import Packets
from progressive import Writer
from replay import TicketGrid
from weights import weight_units


def fixture(rare):
    n,pool=192,128
    keys=np.zeros((n,128),dtype='<u2');values=np.zeros_like(keys);qwords=np.zeros((2,128),dtype='<u2')
    if rare:
        keys[0,0]=0xc100;values[0,0]=0x3f80;qwords[:,0]=0x4280  # -8, 1 and 64 in BF16
    writer=Writer()
    for _ in range(n):writer.append(keys)
    packet=Packets(writer);layout=packet.layout();qg=native_grid(qwords);q=integers(qwords,qg)
    kg=native_grid(keys);dots=integers(keys,kg) @ q.T;maximum=dots.max(axis=0)
    numeric=TicketGrid(kg+qg);lo,hi=numeric.bounds(dots,maximum)
    codes=low_grid_words(values);norm=np.array([weight_units(c) for c in np.frombuffer(codes,'<u2',count=n)],dtype=object)
    old_failed=False
    try:
        truncate_head(keys,kg,q,maximum,numeric,np.ones(n,dtype=bool),lo,hi,norm,pool,0)
    except AssertionError as err:
        assert str(err)=='complete original pool must pass these native tests';old_failed=True
    assert old_failed
    if rare:assert lo[0,0]==0 and hi[0,0]==1
    audits=dense_audits(values,lo,hi);runs={}
    for mode,eager in (('lazy',False),('eager',True)):
        heads,stats,_,_=execute('RMS_value',eager,packet,layout,8832,keys,values,q,native_grid(keys[pool:]),qg,[low_grid_words(values[:pool])])
        assert stats['original_key_rows']==n and stats['original_value_rows']==n
        errors=[]
        for h,(ids,words,info) in enumerate(heads):
            assert info['exhausted_mass_only_RMS_fallback'] and len(ids)==n and not np.any(words)
            errors.append(audit_result(audits[h],words,'RMS_value'))
        runs[mode]={'original_keys':n,'original_values':n,'normalized_error_upper_times_1e8':errors,
                    'all_gate_metadata_plus_original_K_B':stats['all_gate_metadata_plus_original_K_B'],
                    'cold_index_and_original_KV_B':stats['cold_index_and_original_KV_B']}
    return {'original_static_value_gate_exhaustion_reproduced':True,'positive_value_zero_floor':rare,'corrected_issuers':runs}


if __name__=='__main__':
    print(json.dumps({'all_zero':fixture(False),'rare_positive':fixture(True)},sort_keys=True,indent=2))
