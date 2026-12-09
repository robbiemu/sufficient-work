"""Check a held fine page across an actual width promotion and sparse overflow before committing native backing."""
import argparse
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import struct
import sys

import numpy as np


def main(folder,repo,cfg,out):
    sys.path.insert(0,str(folder))
    source=folder/'replay_backing.py'
    if not source.exists():
        source=folder/'replay.py'
    spec=importlib.util.spec_from_file_location('held_backing_replay',source)
    replay=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(replay)
    import packed_backing as packed
    mod=replay.hull
    mod.configure(repo,cfg)

    def writer(m_scale):
        b=np.zeros((),dtype=mod.POLY)
        b['a'][:,0]=4096
        b['M']=np.broadcast_to(np.eye(128,dtype=np.int16)*m_scale,(4,128,128))
        return mod.Writer([b.tobytes()]*2,mod.ph.Records(np.eye(128,dtype=np.int64)*512,np.full(128,2,dtype=int)))

    n=16512
    k=np.zeros((n,128),dtype='<u2')
    k[:16256,0]=0x3f80
    k[16256:,0]=0x4040
    v=np.full_like(k,0x3f80)
    q=np.zeros((4,128)); q[:,0]=1
    w=writer(1024)
    store=packed.Backing(packed.encode_bank(k[:128]))
    first=replay.publication(w,store,k,v,16256)
    old=mod.Reader(w,q,0,'conditional',{})
    conf=mod.Reader(w,q,0,'conditional',{})
    old.get((0,8))
    gid=sha256(old.native_grid).hexdigest()
    expect=conf.get((16000,8))
    oldstore=store.reader(k[16256:16257])
    oldstore[[0]]
    appended=replay.publication(w,store,k,v,16384)
    assert w.raw_m==w.fine.m==store.rows==16384
    assert set(w.refinement)=={(256,0),(256,1)}
    assert len(old.refinement_stream)==len(conf.refinement_stream)==16256
    assert len(w.refinement[256,0])==16384
    assert sha256(old.native_grid).hexdigest()==gid!=sha256(w.native_grid).hexdigest()
    assert np.array_equal(old.get((16000,8)),expect)
    assert np.array_equal(oldstore[[12000,16256]],k[[12000,16256]])
    assert appended['old_original_K_B']==16256*256
    assert appended['old_packed_K_B']==first['packed']['cumulative_retained_K_B']
    more=replay.publication(w,store,k,v,n)
    trailing=mod.Reader(w,q,0,'conditional',{})
    before=trailing.ledger()['conditional_lines']
    trailing.get((16384,16))
    assert trailing.ledger()['conditional_lines']==before

    small=k[:129].copy()
    small[:64,1]=0x4180
    small[64:128,1]=0xc180
    wt=writer(28672)
    ss=packed.Backing(packed.encode_bank(k[:128]))
    error=None
    try:
        replay.publication(wt,ss,small,v[:129],128)
    except AssertionError as exc:
        error=type(exc).__name__
    published_sparse=wt.raw_m
    published_store=ss.rows
    assert wt.disabled
    if published_store!=128:
        ss.append(small[:128])
    ref={'offset':0,'visible':129,'pool':128,'split':{'query_K_B':33024},'signed':{'query_K_B':33024}}
    response=mod.serve_one(wt,q,small,v[:129],ref,{},65536,'conditional',struct.unpack('<d',wt.norm)[0],packed=ss)
    assert response['fallback'] and response['normalized_error_ceiling'][0]<.05
    assert response['paid_K_B']==128+ss.resident_bytes()+256
    record=dict(source_sha256=sha256(Path(mod.__file__).read_bytes()).hexdigest(),first_support_B=16256,
                promoted_new_support_B=16384,held_old_grid_sha256=gid,new_grid_sha256=sha256(w.native_grid).hexdigest(),
                old_reader_fine_bytes=old.ledger()['fine_codes'],packed_old_reads_on_promotion=appended['old_packed_K_ledger'],
                packed_old_read_B=appended['old_packed_K_B'],trailing_old_packed_read_B=more['old_packed_K_B'],
                partial_index_overflow=dict(exception=error,logical_pool=published_sparse,published_backing_pool=published_store,
                                            reason=wt.disabled,complete_fallback_after_source_append=response['paid_K_B']))
    out.write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')
    print(record)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    for key in ('folder','repo','cfg','out'):
        parser.add_argument(key,type=Path)
    main(**vars(parser.parse_args()))
