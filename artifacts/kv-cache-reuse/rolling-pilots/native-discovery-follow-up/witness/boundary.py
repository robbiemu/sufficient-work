"""Boundary regressions for the set code, original-row tie and dense reader."""
import argparse,json,struct
from itertools import combinations
from pathlib import Path
import numpy as np
import witness_support as witness
import witness_hull as h

def test(repo,cfg,out):
    h.configure(repo,cfg)
    grid=witness.GAPS
    for triple in combinations(range(16),3):
        rank=witness.comb_rank(*triple)
        bit=int(witness.MASKS[rank])
        assert [j for j in range(16) if bit&(1<<j)]==list(triple)
    gaps=np.arange(65536,dtype=np.int64)
    digits=np.searchsorted(grid,gaps,side='right')-1
    assert np.all(grid[digits]<=gaps) and np.all(grid[np.minimum(digits+1,63)]>gaps)
    raw=np.repeat(np.arange(16,dtype=np.int64)[None,:],65536,axis=0)-40000
    raw[np.arange(len(raw)),gaps%16]+=gaps
    cap,word=witness.pack(raw,1)
    valid=((witness.MASKS[word.astype(np.int64)&1023,None].astype(np.int64)>>np.arange(16))&1).astype(bool)
    decoded=cap[:,None]-np.where(valid,0,grid[word.astype(np.int64)>>10,None])
    assert (decoded>=raw).all()
    # Force every sealed score to exactly tie the original suffix. Earliest
    # semantics give row 0 on all heads, and inclusive outward caps reach every key.
    book=np.zeros((),dtype=h.POLY)
    book['a'][:,0]=4096
    book['M']=np.broadcast_to(np.eye(h.D,dtype=np.int16)*1024,(4,h.D,h.D))
    fine=h.ph.Records(np.eye(h.D,dtype=np.int64)*512,np.full(h.D,2,dtype=int))
    index=h.Writer([book.tobytes()]*2,fine)
    rows=np.zeros((257,128),dtype='<u2')
    value=np.full_like(rows,0x3f80)
    q=np.zeros((4,h.D),dtype=float)
    q[:,0]=1.
    index.write(rows,128,value)
    reader=h.Reader(index,q,0,'conditional',{})
    keys=h.walker.KeyReads(q,rows,128,129)
    win,*_=h.canonical_pivot(h.walker.pivot,h.p.ref.dyadic_roots(128),reader,keys)
    assert win==[0]*4 and len(keys.dots)==129 and len(reader.fine_lines)==32
    reader2=h.Reader(index,q,0,'conditional',{})
    old_value=reader2.get((80,4))
    index.write(rows,256,value)
    assert np.array_equal(reader.get((80,4)),old_value)
    assert np.array_equal(reader.row_fine(13),reader2.row_fine(13))
    # Corrupt a witness rank, then observe a real priced fallback with sunk
    # metadata and the already-paid suffix. Exact raw words remain addressable.
    n=257;m=256
    stream=index.refinement[128,0]
    record=np.frombuffer(stream,dtype=h.SUPPORT,count=1)
    record['w'][0,0,0]=1023
    del record
    ref=dict(pool=m,visible=n,offset=0,split={'query_K_B':0},signed={'query_K_B':0})
    result=h.serve_one(index,q,rows,value,ref,{},65536,'conditional',struct.unpack('<d',index.norm)[0])
    assert result['fallback'] and 'invalid witness' in result['reason']
    assert result['fallback_K_B']==n*256 and result['sunk_K_before_dense_B']>=2*256
    assert result['paid_K_B']==sum(result['ledger'].values())+result['sunk_K_before_dense_B']+result['fallback_K_B']
    answer=dict(all_subset_ranks=560,all_integer_decrements=65536,tested_grid_cells=raw.size,
                tied_pool=128,tie_winners=win,purchased_tie_pool=128,fine_tie_rows=128,old_snapshot_replay=True,
                corrupt_witness_fallback=result,example=witness.fixture())
    out.write_text(json.dumps(answer,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ('repo','cfg','out'):p.add_argument(n,type=Path)
    test(**vars(p.parse_args()))
