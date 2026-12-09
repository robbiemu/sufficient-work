"""Replay exact native witness-gated sampling on the original paid packed store."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct
import sys
import numpy as np
import witness_hull as hull
import witness_support as witness

def run(repo,raw,cfg,out,lengths,external):
    assert __debug__ and np.__version__=='2.5.5'
    packet=hull.configure(repo,cfg)
    packed_path=packet/'regional-hull/packed-backing'
    sys.path.insert(0,str(packed_path))
    import replay_backing as backing
    from packed_backing import Backing,encode_bank
    cal=hull.ph.CAL
    if external=='ruler':
        cal=tuple(s for s in cal if s.startswith('ruler-'))
        hull.ph.CAL=hull.cells.CAL=cal
    ref_path=packed_path/('paid64-final-center.json' if external=='all' else 'ladder-final-center.json')
    prior={(row['nominal'],row['offset']):row for c in json.loads(ref_path.read_bytes())['cases'] for row in c['rows']}
    matches=json.loads((packet/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())['cases']
    words={(r['case'],r['offset']):r for r in json.loads((packet/'bound-slack/ladder/hierarchical-pg19.json').read_bytes())['results']}
    train=raw/'ruler-65536/layer_17.npz'
    digest=hull.ph.prior.digest
    assert digest(train)==backing.TRAIN_PIN
    with np.load(train,allow_pickle=False) as z:
        codec=encode_bank(z['k'][:,0])
    report=dict(config_sha256=digest(cfg),reference_sha256=digest(ref_path),training={s:digest(raw/s/'layer_17.npz') for s in cal},
                fixture=witness.fixture(),calibration=external,cases=[],
                source_sha256={name:digest(Path(__file__).with_name(name)) for name in ('derive_witness.py','witness_hull.py','witness_walk.py','witness_physical.py','witness_support.py','replay.py')})
    for case in matches:
        nominal=case['nominal']
        if nominal not in lengths:continue
        phases=(nominal-448,nominal-65)
        hull.cells.PHASES['target']=phases
        name='pg19-'+str(nominal)
        assert name not in cal
        source=raw/name/'layer_17.npz'
        assert case['archive_sha256']==digest(source)
        assert digest(cfg)==json.loads(source.with_name('manifest.json').read_bytes())['checkpoint_sha256']['config.json']
        with np.load(source,allow_pickle=False) as z:
            k=z['k'][:,0];v=z['v'][:,0];q=hull.ph.prior.decode(z['q'][:,:4]);pos=z['query_positions']
        assert tuple(int(pos[i]) for i in (0,383))==phases
        basis,widths=hull.ph.train(raw,'external-target',256)
        writer=hull.Writer(hull.learn(raw,phases,cal),hull.ph.Records(basis,widths),phases)
        store=Backing(codec)
        published=[]
        result=dict(nominal=nominal,archive_sha256=digest(source),phase_bank_sha256=[sha256(t).hexdigest() for t in writer.books],
                    publications=published,rows=[])
        report['cases'].append(result)
        bill={'split':0,'signed':0}
        for ref in case['rows']:
            m,off=ref['pool'],ref['offset']
            for seal in case['publication']:
                if writer.raw_m<seal['pool']<=m:
                    ps=backing.publication(writer,store,k,v,seal['pool'])
                    ps['witness_records_write_B']=writer.history[-1]['conditional_write_B']
                    ps['current_resident_witness_B']=sum(map(len,writer.refinement.values()))
                    ps['current_resident_index_B']=sum(map(len,writer.records.values()))+ps['current_resident_witness_B']+sum(map(len,writer.books))+len(writer.header)+hull.ph.align(len(writer.fine.rails))+hull.ph.align(len(writer.fine.codes))+hull.ph.align(len(writer.fine.basis_B)+len(writer.fine.widths_B)+len(writer.fine.global_grid()))
                    published.append(ps)
            print('published',nominal,off,flush=True)
            r=hull.serve_one(writer,q[off],k,v,ref,words[case['case'],off],nominal,'conditional',struct.unpack('<d',writer.norm)[0],packed=store)
            expected=prior[nominal,off]
            for field in ('output_sha256','transcript','stops','pivot','V_B','upper_RMS'):
                assert r[field]==expected[field],(nominal,off,field)
            r['packed_conditional_K_B']=expected['paid_K_B']
            r['packed_conditional_fine_rows']=expected['native_rows_with_fine_codes']
            r['lifecycle']=backing.key_lifecycle(case,published,r,bill)
            r['prior_lifecycle']=expected['lifecycle']['comparisons']
            r['packed_exact_resident_B']=store.resident_bytes()
            result['rows'].append(r)
            print('issued',nominal,off,r['paid_K_B'],r['native_rows_with_fine_codes'],r['singleton_queries_before_fine'],r['ordinary_paid']['ordinary_upper'],flush=True)
            out.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ('repo','raw','cfg','out'):p.add_argument(n,type=Path)
    p.add_argument('--lengths',nargs='+',type=int,default=[65536])
    p.add_argument('--external',choices=['all','ruler'],default='all')
    run(**vars(p.parse_args()))
