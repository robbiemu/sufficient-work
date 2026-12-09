"""Compare published packed streams and actual requested byte ranges against prediction from the incoming BF16 words."""
import argparse
from collections import defaultdict
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np


def align(x):
    return -(-x//128)*128


def requested_lines(start,end):
    return range(start//128,(end+127)//128)


def load_dispatch(folder):
    sys.path.insert(0,str(folder))
    source=folder/'replay_backing.py'
    if not source.exists():
        source=folder/'replay.py'
    spec=importlib.util.spec_from_file_location('backing_runner',source)
    runner=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    import packed_backing as packed
    return runner,packed


class Wire:
    def __init__(self,store,words):
        self.words=words
        self.store=store
        self.bank=store.bank
        e=((words>>7)&255).astype(np.int16)
        shift=np.frombuffer(self.bank,dtype='u1',count=128)
        lens=np.frombuffer(self.bank,dtype='u1',count=256,offset=128)
        lengths=np.minimum(128,(lens[(e-shift)&255].sum(axis=1,dtype=np.int64)+7)//8)
        self.lengths=lengths[:len(lengths)//128*128].reshape(-1,128)
        self.within=np.pad(self.lengths.cumsum(axis=1),((0,0),(1,0)))
        page_bytes=128+align(self.within[:,-1])
        self.starts=np.r_[0,page_bytes.cumsum()]

    def check_state(self,rows):
        p=rows//128
        s=self.store
        assert rows==s.rows and len(s.directory)==align(p*8) and len(s.signed_mantissas)==rows*128
        assert len(s.exponents)==int(self.starts[p])
        asserted=np.frombuffer(s.directory,dtype='<u8',count=p)
        assert np.array_equal(asserted,self.starts[:p])
        for page in range(p):
            header=np.frombuffer(s.exponents,dtype='u1',offset=int(self.starts[page]),count=128)
            assert np.array_equal(header,self.lengths[page])
        w=self.words[:rows]
        mantissa=np.frombuffer(s.signed_mantissas,dtype='u1').reshape(-1,128)
        assert np.array_equal(mantissa,((w>>8)&128)|(w&127))
        predicted=rows*128+align(p*8)+int(self.starts[p])+384
        assert predicted==s.resident_bytes()
        return predicted

    def read_ledger(self,pool,rows):
        result={k:set() for k in ('bank','directory','exponents','signed_mantissas','raw_suffix')}
        for row in rows:
            if row>=pool:
                start=2*(row-pool)
                result['raw_suffix'].update((start,start+1))
            else:
                p,j=divmod(row,128)
                result['bank'].update(range(3))
                result['directory'].add(p//16)
                page=int(self.starts[p])
                result['exponents'].add(page//128)
                begin=page+128+int(self.within[p,j])
                end=page+128+int(self.within[p,j+1])
                result['exponents'].update(requested_lines(begin,end))
                result['signed_mantissas'].add(row)
        return result


def fingerprint(writer):
    f=writer.fine
    return dict(codes=len(f.codes),rails=len(f.rails),global_grid=getattr(writer,'native_grid',None),
                levels={k:len(v) for k,v in writer.records.items()},sub={k:len(v) for k,v in writer.refinement.items()})


def main(repo,raw,cfg,folder,receipt,conditional,exact_audit,out,external):
    runner,packed=load_dispatch(folder)
    numbers=json.loads(receipt.read_bytes())
    reference={(c['nominal'],r['offset']):r for c in numbers['cases'] for r in c['rows']}
    original={(r['nominal'],r['offset']):r for r in json.loads(exact_audit.read_bytes())['results']}
    packet=repo/'artifacts/kv-cache-reuse/rolling-pilots'
    baseline={c['nominal']:c for c in json.loads((packet/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())['cases']}
    pub=runner.publication
    query=runner.hull.serve_one
    opened=packed.Backing.reader
    read=packed.Reads.read
    get=packed.Reads.__getitem__
    wires={}
    active=[]
    rowlog={}
    bytestream={}
    receipts=[]
    summaries=[]
    accumulated=defaultdict(list)
    budget=defaultdict(int)

    def open_reader(store,suffix):
        r=opened(store,suffix)
        if store in wires:
            active.append(r)
            rowlog[r]=set()
            bytestream[r]=defaultdict(set)
        return r

    def byte_read(r,name,pos,size):
        if r in bytestream:
            bytestream[r][name].update(requested_lines(pos,pos+size))
        return read(r,name,pos,size)

    def row_read(r,ids):
        words=get(r,ids)
        if r in rowlog:
            enumerated=range(*ids.indices(r.pool+len(r.suffix))) if isinstance(ids,slice) else ids
            enumerated=np.asarray(list(enumerated),dtype=np.int64)
            assert np.array_equal(words,wires[r.backing].words[enumerated])
            rowlog[r].update(enumerated.tolist())
        return words

    def verify_reads(r):
        want=wires[r.backing].read_ledger(r.pool,rowlog[r])
        got=bytestream[r]
        for name in ('bank','directory','exponents','signed_mantissas'):
            assert want[name]==got[name],name
        counts={key:len(by)*128 for key,by in want.items()}
        assert counts==r.ledger()
        return counts

    def publication(w,store,words,values,pool):
        if store not in wires:
            wires[store]=Wire(store,words)
        old=store.rows
        assert w.raw_m==old
        before=fingerprint(w)
        start=len(active)
        record=pub(w,store,words,values,pool)
        readers=active[start:]
        assert len(readers)==1
        expected_reads=verify_reads(readers[0]); old_B=sum(expected_reads.values())
        assert old_B==record['old_packed_K_B']
        old_ID=sorted(rowlog[readers[0]])
        if 'old_original_K_B' in record:
            assert len(old_ID)*256==record['old_original_K_B']
        bank=wires[store]
        resident=bank.check_state(pool)
        a,b=old//128,pool//128
        expected=dict(new_rows=pool-old,signed_mantissa_write_B=(pool-old)*128,exponent_pages_write_B=int(bank.starts[b]-bank.starts[a]),
                      exponent_directory_write_B=len(requested_lines(8*a,8*b))*128,exponent_directory_reread_B=128 if a%16 else 0,
                      exponent_bank_write_B=0 if a else 384,cumulative_retained_K_B=resident)
        assert expected==record['packed']
        cur=fingerprint(w)
        fine=cur['codes']-before['codes']+len(requested_lines(before['rails'],cur['rails']))*128+(128 if before['rails']%128 else 0)
        if before['global_grid']!=cur['global_grid']:
            fine+=len(cur['global_grid'])
        if not old:
            fine+=len(w.fine.basis_B)+len(w.fine.widths_B)
        coarse=len(w.header)+(0 if old else sum(map(len,w.books)))
        for name in ('levels','sub'):
            coarse+=sum(v-before[name].get(key,0) for key,v in cur[name].items())
        assert fine==record['fine_transfers_B'] and coarse==record['coarse_transfers_B']
        packs=sum(expected[k] for k in expected if k.endswith(('_write_B','_reread_B')))
        total=fine+coarse+old_B+packs
        accumulated[store].append(total)
        receipts.append(dict(pool=pool,start=old,fine_B=fine,coarse_B=coarse,packed_transfers_B=packs,
                             resident_backing_B=resident,old_input_K_B=old_B,old_exact_rows=len(old_ID)))
        return record

    def paid(w,q,k,v,ref,guard,nominal,mode,vmax,packed=None):
        start=len(active)
        result=query(w,q,k,v,ref,guard,nominal,mode,vmax,packed)
        if packed is None:
            return result
        watchers=active[start:]
        ledgers=[verify_reads(r) for r in watchers]
        if result['fallback']:
            assert len(watchers)==2
            assert sum(ledgers[1].values())==result['fallback_K_B']
            assert len(rowlog[watchers[1]])==ref['visible']
            return result
        assert len(watchers)==1
        observed=ledgers[0]
        entered=np.asarray(sorted(rowlog[watchers[0]]),dtype='<u4')
        digest=sha256(entered.tobytes()).hexdigest()
        off=ref['offset']
        inp=original[(nominal,off)]
        assert digest==inp['raw_K_ID_sha256']
        evaluation=reference[(nominal,off)]
        assert observed==evaluation['packed_exact_K_ledger']
        paid_K=sum(observed.values())+sum(inp['ledger'].values())
        assert paid_K==result['paid_K_B']==evaluation['paid_K_B']
        base=baseline[nominal]
        c=base['rows'][0]
        # Price the original exact suffix and every subsequent token arrival,
        # even the words later committed into a separately written packed page.
        tail=(c['visible']-c['pool']+ref['visible']-c['visible'])*256
        assert tail==evaluation['lifecycle']['common_raw_tail_K_writes_B']
        produced=tail+sum(accumulated[packed])
        assert produced==evaluation['lifecycle']['cumulative_candidate_publication_K_B']
        comparison={}
        for arm in ('signed','split'):
            baseline_pub=tail
            for row in base['publication']:
                if row['pool']<=ref['pool']:
                    rec=row['layouts'][arm]
                    baseline_pub+=sum(rec[key] for key in ('data_write_B','directory_write_B','directory_old_read_B'))
            budget[packed,arm]+=ref[arm]['query_K_B']-paid_K
            advantage=baseline_pub-produced+budget[packed,arm]
            assert advantage==evaluation['lifecycle']['comparisons'][arm]['cumulative_K_saving_with_measured_queries_B']
            comparison[arm]=advantage
        summaries.append(dict(nominal=nominal,offset=off,index_K=sum(inp['ledger'].values()),
                              native_ledger=observed,native_exact_ID_sha256=digest,total_K_B=paid_K,
                              cumulative_publication_K_B=produced,common_tail_write_B=tail,fused_plus_queries_saving_B=comparison))
        return result

    # The runner's synthetic lease regression is already checked separately.
    # Its calls construct a writer without Backing and never reach these observers.
    levels=[str(c['nominal']) for c in numbers['cases']]
    sys.argv=['packed_check',str(repo),str(raw),str(cfg),str(conditional),str(out.with_suffix('.replay.json')),
              '--lengths',*levels,'--external',external]
    with patch.object(runner,'publication',publication),patch.object(runner.hull,'serve_one',paid),patch.object(packed.Backing,'reader',open_reader),patch.object(packed.Reads,'read',byte_read),patch.object(packed.Reads,'__getitem__',row_read):
        runner.main()
    echo=out.with_suffix('.replay.json')
    assert echo.read_bytes()==receipt.read_bytes()
    echo.unlink()
    out.write_text(json.dumps(dict(packed_source_sha256=sha256(Path(runner.hull.__file__).read_bytes()).hexdigest(),
                                   reference_sha256=sha256(receipt.read_bytes()).hexdigest(),rows=summaries,appends=receipts),
                              indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    for key in ('repo','raw','cfg','folder','receipt','conditional','exact_audit','out'):
        parser.add_argument(key,type=Path)
    parser.add_argument('--external',choices=['all','ruler'],default='all')
    main(**vars(parser.parse_args()))
