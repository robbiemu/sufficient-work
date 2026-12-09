"""Replay the raw incumbent and complete witnessed pivot before any mark is read."""
import argparse,json
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
import witness_hull as h

def run(repo,raw,cfg,source,out,external,offsets,coarse_phases):
    packet=h.configure(repo,cfg)
    sys.path.insert(0,str(packet/'regional-hull/packed-backing'))
    import replay_backing as backing
    from packed_backing import Backing,encode_bank
    assert 0<=min(offsets)<=max(offsets)<=383 and offsets==sorted(set(offsets))
    assert __debug__ and np.__version__=='2.5.5'
    digest=h.ph.prior.digest
    digest_archive=digest(source)
    assert digest_archive in ('539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495',
                              '85b49f917cc222d4c423c2902afc8ee678901e2fc5d293828c76098a78ce3c6d')
    h.cells.PHASES['target']=(65088,65471)
    phases=tuple(coarse_phases)
    assert len(phases)==2 and phases[0]<phases[1]
    assert digest(cfg)==json.loads(source.with_name('manifest.json').read_text())['checkpoint_sha256']['config.json']
    training=h.ph.CAL if external=='all' else tuple(x for x in h.ph.CAL if x.startswith('ruler-'))
    h.ph.CAL=h.cells.CAL=training
    basis,widths=h.ph.train(raw,'external-target',256)
    writer=h.Writer(h.learn(raw,phases,training),h.ph.Records(basis,widths),phases)
    train=raw/'ruler-65536/layer_17.npz'
    assert digest(train)==backing.TRAIN_PIN
    with np.load(train,allow_pickle=False) as f:
        store=Backing(encode_bank(f['k'][:,0]))
    with np.load(source,allow_pickle=False) as f:
        k=f['k'][:,0];v=f['v'][:,0];q=h.ph.prior.decode(f['q'][:,:4]);pos=f['query_positions']
    rec=dict(archive_sha256=digest_archive,training=training,config_sha256=digest(cfg),
             producer_sha256=digest(Path(__file__)),coarse_phases=phases,fine_phases=list(h.cells.PHASES['target']),coarse_bank_sha256=[sha256(x).hexdigest() for x in writer.books],rows=[])
    for off in offsets:
        n=int(pos[off])+1
        m=((n-64)//128)*128
        for seal in (65024,65152,65280,65408):
            if writer.raw_m<seal<=m:
                backing.publication(writer,store,k,v,seal)
        assert writer.raw_m==m
        phase=int(np.argmin(np.abs(np.array(phases)-(n-1))))
        caps=h.Reader(writer,q[off],phase,'conditional',{})
        paid=store.reader(k[m:n])
        keys=h.walker.KeyReads(q[off],paid,m,n)
        roots=h.p.ref.dyadic_roots(m)
        win,dots,lower,shift=h.canonical_pivot(h.walker.pivot,roots,caps,keys)
        parts=caps.ledger();amounts=paid.ledger()
        # Verifier-only exact scores over the original fixed dyadic lattices.
        ki=h.ph.checked_lattice(h.ph.prior.decode(k[:n]),h.ph.K_SHIFT,'verifier keys')
        qi=h.ph.checked_lattice(q[off],h.ph.Q_SHIFT,'verifier query')
        assert h.ph.row_l1(qi)*h.ph.peak_abs(ki)<2**63
        exact=qi@ki.T
        assert np.array_equal(exact.argmax(1),win)
        r=dict(offset=off,visible=n,pool=m,phase_bank=phase,winners=win,
               exact_K_parts=amounts,index_K_parts=parts,paid_K_B=sum(parts.values())+paid.paid_bytes(),
               sealed_exact_K_rows=len(keys.dots)-(n-m),fine_rows=4*len(caps.fine_lines),
               pre_fine_rows=len(caps.probed_rows),raw_IDs_sha256=sha256(np.array(sorted(keys.dots),dtype='<u4').tobytes()).hexdigest())
        rec['rows'].append(r)
        print(off,r['paid_K_B'],r['pre_fine_rows'],r['fine_rows'],r['sealed_exact_K_rows'],flush=True)
        out.write_text(json.dumps(rec,sort_keys=True,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ('repo','raw','cfg','source','out'):p.add_argument(n,type=Path)
    p.add_argument('--external',choices=['all','ruler'],required=True)
    p.add_argument('--coarse-phases',nargs=2,type=int,default=[65088,65471])
    p.add_argument('--offsets',nargs='+',type=int,required=True)
    run(**vars(p.parse_args()))
