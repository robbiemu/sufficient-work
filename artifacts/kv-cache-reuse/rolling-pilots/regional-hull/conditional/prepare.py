"""Prepare frozen operands, external phase banks and the physical fine-code control."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np

def save(path, key, arr):
    np.save(path / (key + '.npy'), arr, allow_pickle=False)

def main(repo, raw, cfg, output):
    packet=repo/'artifacts/kv-cache-reuse/rolling-pilots'
    os.environ['K_BOUND_EXACT']=str(packet/'bound-slack/exact')
    os.environ['K_SMOLLM3_CONFIG']=str(cfg)
    sys.path.insert(0,str(packet/'projected-bounds/exact/checked'))
    import physical_rows as ph
    src=raw/'pg19-65536/layer_17.npz'
    assert ph.prior.digest(src)==ph.prior.TEST_SHA
    assert ph.prior.digest(cfg)==json.loads(src.with_name('manifest.json').read_text())['checkpoint_sha256']['config.json']
    end=65408
    ledger=json.loads((packet/'bound-slack/ladder/ladder-pg19-v2.json').read_text())
    history=next(a for a in ledger['cases'] if a['nominal']==65536 and 'pg19' in a['case'])
    with np.load(src,allow_pickle=False) as f:
        words=f['k'][:,0]
        keys=ph.prior.decode(words)
        queries=ph.prior.decode(f['q'][:,:4])
        positions=f['query_positions']
    print('loaded source',queries.shape, flush=True)
    save(output,'k',keys); save(output,'q',queries[[0,383]]); save(output,'pos',positions[[0,383]])
    for idx,row in enumerate(history['rows']):
        off,m,n=row['offset'],row['pool'],row['visible']
        assert n==positions[off]+1
        seed=ph.ref.seed_for(('smollm3','pg19',65536,17,0,n-1),0)
        u=ph.ref.ClockForest(ph.ref.dyadic_roots(m),seed).complete(m)
        assert ph.prior.sha(u.astype('<f8').tobytes())==row['shared_mark_sha256']
        save(output,'marks'+str(off),u)
        save(output,'tau'+str(off),2.**(-np.array(row['stops'])/4))
    bank, bits=ph.train(raw,'external-ends',256)
    pub=ph.Records(bank,bits)
    for off,m in ((0,65024),(383,end)):
        pub.write(words[pub.m:m])
        side=ph.Reader(pub,queries[off])
        upper=np.transpose(np.stack([side.block(j)[0] for j in range(m//ph.wire.LEAF)]),(1,0,2)).reshape(4,m)
        assert (upper>=queries[off]@keys[:m].T/np.sqrt(128.)-1e-10).all()
        save(output,'fine'+str(off),upper)
    print('built fine',flush=True)
    with np.load(raw/'ruler-65536/layer_17.npz', allow_pickle=False) as f:
        ext=ph.prior.decode(f['k'][:65024,0])
    local=ext.reshape(-1,128,128); local=(local-local.mean(axis=1,keepdims=True)).reshape(-1,128)
    save(output,'kcov',local.T@local/len(local))
    save(output,'kmn',ext.mean(axis=0))
    save(output,'kdev',ext[::16])
    for off,pos in zip((0,383),positions[[0,383]],strict=True):
        arr=ph.training_queries(raw,ph.CAL,(int(pos),)).reshape(-1,4,128)
        save(output,'ext'+str(off),arr)
    print('created diagnostics',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for name in ('repo','raw','cfg','output'):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    main(**vars(a))
