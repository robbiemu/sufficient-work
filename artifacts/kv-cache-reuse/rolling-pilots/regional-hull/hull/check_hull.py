"""Exercise sparse-cap domain fallback and the seventh-vertex compression boundary."""
from fractions import Fraction
import argparse
import json
from pathlib import Path
import struct
import numpy as np

import paired_hull as mod

def run(repo,cfg,out):
    mod.configure(repo,cfg);ph=mod.ph
    bank=np.zeros((),dtype=mod.POLY)
    bank['M']=np.broadcast_to(np.eye(128,dtype=np.int16)*4096,(4,128,128))
    bank['a'][:,0]=4096
    words=np.zeros((129,128),dtype='<u2');words[:128,0]=0x4280;words[-1,0]=0x3f80
    vals=np.zeros_like(words);vals[:84,0]=0x3f80;vals[84:,0]=0xbf80
    query=np.zeros((4,128),dtype='<u2');query[:,0]=0x5000
    ref=dict(pool=128,visible=129,offset=0,split=dict(query_K_B=129*256),signed=dict(query_K_B=129*256))
    states=[]
    for name in ('query_overflow','publication_off_lattice'):
        writer=mod.Writer([bank.tobytes(),bank.tobytes()],ph.Records(np.eye(128,dtype=np.int64)*512,np.full(128,2,dtype=int)))
        if name=='publication_off_lattice':
            words[1,1]=1
        writer.write(words,128,vals)
        result=mod.serve_one(writer,ph.prior.decode(query),words,vals,ref,{},65536,'frontier',struct.unpack('<d',writer.norm)[0])
        assert result['fallback']
        assert max(result['normalized_error_ceiling'])<=0.05
        assert result['fallback_K_B']==result['fallback_V_B']==33024 and result['norm_B']==128
        x=np.zeros((4,128),dtype='<f4')
        x[:,0]=.3125
        assert result['output_sha256']==ph.prior.sha(x.tobytes())
        states.append(dict(name=name,result=result,published=writer.history))
    for name,tail in (('zero_values',1),('unobserved_energy',1),('indeterminate_anchor',20)):
        n=128+tail
        wr=mod.Writer([bank.tobytes(),bank.tobytes()],ph.Records(np.eye(128,dtype=np.int64)*512,np.full(128,2,dtype=int)))
        key=np.zeros((n,128),dtype='<u2');key[128:,0]=0x4280
        query=np.zeros((4,128),dtype='<u2');query[:,0]=0x4280
        value=np.zeros_like(key)
        if name=='unobserved_energy':
            value[0,0]=0x3f80
        if name=='indeterminate_anchor':
            value[:,0]=0x3f80
        wr.write(key,128,value)
        ref=dict(pool=128,visible=n,offset=0,split=dict(query_K_B=n*256),signed=dict(query_K_B=n*256))
        result=mod.serve_one(wr,ph.prior.decode(query),key,value,ref,{},65536,'frontier',struct.unpack('<d',wr.norm)[0])
        assert result['fallback'] and result['norm_B']==128
        assert result['fallback_K_B']==result['fallback_V_B']==n*256
        assert max(result['normalized_error_ceiling'])<=.05
        expected={'zero_values':'zero or nonfinite','unobserved_energy':'positive deterministic energy',
                  'indeterminate_anchor':'indeterminate deterministic anchor'}[name]
        assert expected in result['reason'],result
        if name=='zero_values':assert result['output_sha256']==ph.prior.sha(np.zeros((4,128),dtype='<f4').tobytes())
        if name=='indeterminate_anchor':
            ones=np.zeros((4,128),dtype='<f4');ones[:,0]=1.
            assert result['output_sha256']==ph.prior.sha(ones.tobytes())
        if name!='zero_values':
            assert result['sunk_K_before_dense_B']>=tail*256 and result['sunk_V_before_dense_B']>=tail*256
        states.append(dict(name=name,result=result,published=wr.history))
    ambiguities={}
    for name,wl,wu,mark in (('entry',.49,.51,.5),('heavy',.49,.51,.8)):
        try:
            mod.coarse_entry_gate(np.array([[wl]]),np.array([[wu]]),np.array([mark]))
        except mod.SparseUnavailable as ex:
            ambiguities[name]=str(ex)
        else:raise AssertionError('sparse ambiguity did not trigger fail-closed delivery')
    assert 'first-entry' in ambiguities['entry'] and 'heavy-weight' in ambiguities['heavy']
    # All 129 exact scores tie. The inclusive search buys every sealed
    # challenger and the canonical pivot chooses the first chronological key.
    tied_key=np.zeros((129,128),dtype='<u2')
    v=np.zeros_like(tied_key);v[:,0]=0x3f80
    q=ph.prior.decode(tied_key[:4])
    wr=mod.Writer([bank.tobytes(),bank.tobytes()],ph.Records(np.eye(128,dtype=np.int64)*512,np.full(128,2,dtype=int)))
    wr.write(tied_key,128,v)
    reader=mod.Reader(wr,q,0,'frontier',{})
    operands=mod.walker.KeyReads(q,tied_key,128,129)
    winners,dots,low,nom=mod.canonical_pivot(mod.walker.pivot,ph.ref.dyadic_roots(128),reader,operands)
    assert winners==[0]*4 and len(operands.dots)==129 and np.all(dots==0)
    wr=mod.Writer([bank.tobytes(),bank.tobytes()],ph.Records(np.eye(128,dtype=np.int64)*512,np.full(128,2,dtype=int)))
    wr.write(tied_key,128,v)
    ref=dict(pool=128,visible=128,offset=0,split=dict(query_K_B=32768),signed=dict(query_K_B=32768))
    no_tail=mod.serve_one(wr,q,tied_key,v,ref,{},65536,'frontier',struct.unpack('<d',wr.norm)[0])
    assert no_tail['fallback_K_B']==no_tail['fallback_V_B']==32768 and no_tail['norm_B']==128
    states.append(dict(name='empty_suffix',result=no_tail,published=wr.history))
    # Nine nondominated concave-chain points have increasing penalty radius
    # and an increasingly steep decrease in template projection.
    r=np.arange(9,dtype=np.int64);s=64-r*r
    packets,original_count=mod.hull(s,r)
    assert original_count==9 and len(packets)==mod.TERMS
    for slope in range(32):
        assert max(int(b)+slope*int(a) for a,b in packets)>=int(np.max(s+slope*r))
    old=mod.hull(np.array([7,1,5]),np.array([0,4,2]))[0]
    joint=int(np.max(old[:,0]+old[:,1]));split=7+4
    assert joint==7 and split==11
    output=dict(fallbacks=states,ambiguous_boundaries=ambiguities,tied_exact_pivot=dict(winners=winners,paid_rows=len(operands.dots)),
                compression=dict(original=original_count,retained=packets.tolist()),
                association=dict(points=[[0,7],[4,1],[2,5]],joint_at_unit_slope=joint,separate=split),
                source_sha256=ph.prior.digest(Path(mod.__file__)))
    out.write_text(json.dumps(output,indent=2,sort_keys=True)+'\n')
    print([(x['name'],x['result']['paid_K_B'],x['result']['V_B'],x['result']['reason']) for x in states],packets.tolist())

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for n in ('repo','cfg','out'):ap.add_argument(n,type=Path)
    run(**vars(ap.parse_args()))
