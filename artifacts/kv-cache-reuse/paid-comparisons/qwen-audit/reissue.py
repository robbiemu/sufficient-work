"""Rerun cap8 on four native intervals from the original archived frame streams."""
from pathlib import Path
from types import SimpleNamespace
import hashlib
import json
import sys
import tempfile
import zlib

import numpy as np

sys.path.insert(0,str(Path('finer-cap').resolve()))
from reader8 import cold8

root=Path('seal-boundary')
for l,pos in ((13,16569),(27,16580),(27,16574),(27,16575)):
    tag=f'layer-{l:02}'
    src=root/'results'/tag/'fine'
    n=pos+1
    g=(n-64)//128
    book=json.loads((src/'receipt.json').read_bytes())
    trace=(src/'addresses.zstreams').read_bytes()
    call,=[c for c in book['calls'] if c['position']==pos]
    arch=SimpleNamespace(root=src/f'cap8-root-{g}.bin',ends=src/f'cap8-ends-{g}.bin',body=src/'cap8-frames.bin')
    with np.load(root/'capture'/(tag+'.npz')) as d, tempfile.TemporaryDirectory() as tmp:
        work=Path(tmp)
        q=d['query_words'][d['query_positions'].tolist().index(pos)]
        (work/'K').write_bytes(d['key_words'][:n].tobytes())
        (work/'V').write_bytes(d['value_words'][:n].tobytes())
        (work/'norms.bin').write_bytes((src/'norms.bin').read_bytes()[:256*g])
        for row in call['decisions']:
            if row['method']!='cap8':continue
            part,info,orders,geom,bound,purchases,_=cold8(row['criterion'],l,n,q,arch,work)
            assert part['cold_B']==row['cold_B'] and part['sources']==row['sources']
            assert part['opening']==row['opening']
            for (ids,words),head,hinfo in zip(orders,row['heads'],part['heads'],strict=True):
                assert head['FP32_words_little_endian_hex']==words.tobytes().hex()
                assert all(head[k]==v for k,v in hinfo.items())
            for key,a in zip(('K_first_paid_order','V_first_paid_order','head0_retained_order','head1_retained_order'),purchases,strict=True):
                addr=row['diagnostic_address_streams'][key]
                start=addr['start_B']
                assert zlib.decompress(trace[start:start+addr['payload_B']])==np.asarray(a,dtype='<u4').tobytes()
            print(l,pos,row['criterion'],row['cold_B'],[len(x) for x in purchases])
