"""Exercise frozen cold calls using file-backed original row ports and only the selected archive."""
import json
from pathlib import Path
import struct
import sys
import tempfile
from types import SimpleNamespace
import zlib

import numpy as np

from panel import (D, HERE, KINDS, PANELS, SEARCH, block_writer, decode, digest, grid, ids_digest,
                   load, load_capture, pad, scalar_norms, sequential, summary_wire)

sys.path.insert(0,str(SEARCH/'small-scratch'))
import screen
from moment import Wire
from progressive import Block as PaidBlock


class PaidRows:
    """Gather complete selected original rows. All backing reads pass through read()."""
    def __init__(self, path, events, name):
        self.io = path.open('rb')
        self.rows = path.stat().st_size//256
        self.name, self.events, self.fetched = name, events, {}

    def __len__(self):
        return self.rows

    def __array__(self, *args, **kwargs):
        raise AssertionError('whole-original conversion requested')

    def __array_function__(self, func, types, args, kwargs):
        assert func is np.empty_like and args == (self,) and not kwargs
        return np.empty((self.rows,128),dtype='<u2')

    def __getitem__(self, key):
        ids = np.arange(self.rows)[key]
        assert np.ndim(ids) <= 1
        out = []
        for i in np.atleast_1d(ids):
            i = int(i)
            if i not in self.fetched:
                self.io.seek(256*i)
                row = self.io.read(256)
                assert len(row) == 256
                self.fetched[i] = row
                self.events.append((self.name,i))
            out.append(self.fetched[i])
        v = np.frombuffer(b''.join(out),dtype='<u2').reshape(-1,128)
        return v[0] if np.ndim(ids)==0 else v


def archive(blocks, kg):
    header = pad(struct.pack('<4sIh', b'LP01', len(blocks)*D, kg))
    planes = header+b''.join(b.endpoint+b.hiwire+b.lowire for b in blocks)
    nibbles = header+b''.join(b.endpoint+b.nibble for b in blocks)
    return min(((sequential(planes),'planes'),(sequential(nibbles),'nibbles')),key=lambda r: len(r[0]))


def decode_archive(file, expected):
    wire = file.read_bytes()
    raw_size, packed_size = struct.unpack_from('<QQ',wire)
    raw = zlib.decompress(wire[128:128+packed_size])
    assert len(raw)==raw_size and not any(wire[128+packed_size:])
    magic,pool,kg = struct.unpack_from('<4sIh',raw)
    assert magic==b'LP01' and pool%128==0 and len(raw)==128+8704*(pool//128)
    blocks = []
    for g in range(pool//128):
        start = 128+8704*g
        ep = raw[start:start+512]
        body = raw[start+512:start+8704]
        if expected=='planes':
            hi,lo = body[:4096],body[4096:]
        else:
            assert expected=='nibbles'
            data = np.frombuffer(body,dtype='u1')
            codes = np.column_stack((data&15,data>>4)).ravel().reshape(-1,4)
            powered = np.array([1,4,16,64],dtype='u1')
            hi,lo = ((codes>>2) @ powered).tobytes(), ((codes&3) @ powered).tobytes()
        blocks.append(PaidBlock(ep,hi,lo))
    return SimpleNamespace(header=raw[:128],blocks=blocks),len(wire),digest(wire),expected


class Unpaid:
    def __getattr__(self, name):
        raise AssertionError('unfunded side channel '+name)

    def __len__(self):
        raise AssertionError('unfunded side channel length')


def one(panel,kernel,work):
    capture,subject,_,manifest = PANELS[panel]
    layers = load(subject/'receipt-27.json')
    data,_ = load_capture(capture,manifest,27)
    j = 2
    n = int(data['query_positions'][j])+1
    pool = D*((n-64)//D)
    kw, vw = data['key_words'][:n], data['value_words'][:n]
    ki = decode(kw[:pool],grid(kw[:pool]))
    blocks = [block_writer(kw[i:i+D],ki[i:i+D]) for i in range(0,pool,D)]
    delivered, kind = archive(blocks,grid(kw[:pool]))
    sf = summary_wire(blocks,16)
    codes,_,_ = scalar_norms(vw)
    wires = {'K':kw.tobytes(),'V':vw.tobytes(),'archive':delivered,'spectrum':sf,'norm':codes[:pool].tobytes()}
    for name,raw in wires.items():
        (work/name).write_bytes(raw)
    # Only the reader's prescribed two inputs and explicitly funded side channels enter below.
    query = data['query_words'][j].copy()
    del kw,vw,ki,blocks,wires,delivered,sf,codes,data
    answer = []
    class Summary:
        def __init__(self):
            self.count = 0
        @property
        def size(self):
            return (work/'spectrum').stat().st_size
        def decode(self):
            b = (work/'spectrum').read_bytes()
            self.count += 1
            pos = 128+(pool//128)*256
            return Wire(b[:128],b[128:pos],b[pos:]).decode()

    for reference in layers['calls'][j]['results']:
        criterion,arm = reference['criterion'],reference['arm']
        events = []
        source = {v:PaidRows(work/v,events,v) for v in ('K','V')}
        summary = Summary() if arm!='cap' else Unpaid()
        norm = (work/'norm').read_bytes() if criterion==KINDS[1] else Unpaid()
        archive_calls = []
        def open_published(_packet,_layout):
            archive_calls.append(1)
            return decode_archive(work/'archive',kind)
        old = screen.p.global_eager
        try:
            screen.p.global_eager = open_published
            # A block count is the only field used before the paid archive port is opened.
            desc = SimpleNamespace(blocks=[None]*(pool//128))
            info,_,_ = screen.cold(arm,criterion,desc,Unpaid(),summary,source['K'],source['V'],
                                   query,norm,27,n,kernel,False)
        finally:
            screen.p.global_eager = old
            for port in source.values():
                port.io.close()
        assert archive_calls == [1]
        if arm != 'cap':
            assert summary.count == 1
        for field in ('charged_sources','cold_source_index_B','opening','initial_unopened_bounds_by_head',
                      'bought_K_ID_sha256','retained_ID_union_sha256','compact_private_scratch','common_scratch',
                      'postdecision_original_K_words_in_ID_order_sha256','postdecision_original_V_words_in_ID_order_sha256'):
            assert info[field] == reference[field]
        for computed,expected in zip(info['head_results'],reference['head_results'],strict=True):
            assert all(computed[k]==expected[k] for k in computed)
        for name,key in [('K','bought_K_ID_sha256'),('V','retained_ID_union_sha256')]:
            assert ids_digest(sorted(source[name].fetched)) == reference[key]
        seen_k = sum(x[0]=='K' for x in events)
        first_pool_v = next((j for j,item in enumerate(events) if item[0]=='V' and item[1]<pool),len(events))
        assert all(name!='K' for name,_ in events[first_pool_v:])
        assert set(i for name,i in events[:first_pool_v] if name=='V') == set(range(pool,n))
        answer.append({'arm':arm,'criterion':criterion,'selected_archive_convention':kind,
                       'paid_source_B':info['cold_source_index_B'],'unique_original_K':seen_k,
                       'unique_original_V':sum(x[0]=='V' for x in events),
                       'original_K_complete_before_first_original_pool_V':True,
                       'output_sha256':[h['FP32_sha256'] for h in info['head_results']]})
    return {'panel':panel,'layer':27,'rows':n,'calls':answer}


if __name__ == '__main__':
    with tempfile.TemporaryDirectory(prefix='compact-paired-source-ports-') as tmp:
        kernel = screen.Kernel()
        data = [one(p,kernel,Path(tmp)) for p in PANELS]
    print(json.dumps(data,sort_keys=True,indent=2))
