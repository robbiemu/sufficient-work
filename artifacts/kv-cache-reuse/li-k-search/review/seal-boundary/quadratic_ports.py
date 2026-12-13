"""Reopen each physical four-bit archive snapshot, spectral/norm side stream and exact causal original-row files."""
import argparse
from pathlib import Path
import sys
import tempfile

import numpy as np

from boundary_common import CAP_SHA,HERE,KINDS,LAYERS,NEW,POSITIONS,SUBJECT,arrays,digest,read,write
from address import open_lists

sys.path.insert(0,str(HERE.parent/'append-fine'))
import ports_check as ports
from arithmetic import grid, ids_digest


def run(layer):
    src=arrays(layer)
    folder=SUBJECT/'results'/f'layer-{layer:02}'/'fine'
    expected=read(folder/'receipt.json')['calls']
    wire=(folder/'addresses.zstreams').read_bytes()
    norms=(folder/'norms.bin').read_bytes()
    out=[]
    with tempfile.TemporaryDirectory(prefix='boundary-four-ports-') as tmp:
        home=Path(tmp)
        (home/'frames').symlink_to(folder/'quadratic-frames.bin')
        for g in (127,128,129):
            for suffix,name in (('root','desc'),('ends','ends')):
                (home/f'{name}-{g}').symlink_to(folder/f'quadratic-{suffix}-{g}.bin')
            (home/f'spectral-{g}').symlink_to(folder/f'quadratic-spectrum-{g}.bin')
            (home/f'norms-{g}').write_bytes(norms[:256*g])
        kernel=ports.screen.Kernel()
        for pos,batch in zip(NEW,expected,strict=True):
            n=pos+1
            assert batch['position']==pos
            g=(n-64)//128
            for field,label in [('key_words','K'),('value_words','V')]:
                (home/f'query_{label}').write_bytes(src[field][:n].tobytes())
            query=src['query_words'][POSITIONS.index(pos)].copy()
            for kind in KINDS:
                captured=[]
                old=ports.Rows
                class Metered(old):
                    def __init__(self,*args):
                        super().__init__(*args)
                        captured.append(self)
                try:
                    ports.Rows=Metered
                    fresh=ports.run_call(home,layer,pos,query,'quadratic',kind,kernel)
                finally:
                    ports.Rows=old
                r=next(e for e in batch['decisions'] if (e['method'],e['criterion'])==('quadratic',kind))
                count,prefix_grid,_,_=ports.wire.root_fields((home/f'desc-{g}').read_bytes())
                with (home/'query_K').open('rb',buffering=0) as original:
                    original.seek(32768*g)
                    tail=np.frombuffer(original.read(),'<u2').reshape(-1,128)
                assert count==g and len(tail)==n-128*g
                assert r['key_grid']==min(prefix_grid,grid(tail)) and r['query_grid']==grid(query)
                addrs=open_lists(r,wire,n)
                assert len(captured)==2 and [p.label for p in captured]==['K','V']
                for rows in captured:
                    assert addrs[rows.label+'_first_paid_order']==list(rows.cache)
                b=fresh['bill']
                charges=dict(fine_descriptor_B=b['descriptor_B'],fine_directory_B=b['directory_B'],fine_frames_B=b['frames_B'],
                             spectral_summary_B=b['spectral_B'],value_norm_metadata_B=b['norm_B'],external_tape_B=b['tape_B'],
                             original_K_B=b['original_K_B'],original_V_B=b['original_V_B'])
                assert charges==r['sources'] and sum(charges.values())==r['cold_B']==fresh['total_B']
                assert fresh['max_K_gather_B']==r['max_K_gather_payload_B'] and fresh['max_V_gather_B']==r['max_V_gather_payload_B']
                assert fresh['combined_port_cache_B']==r['source_port_caches_B']
                details=fresh['details']
                assert all(r['opening'][k]==v for k,v in details['opening'].items())
                for source,target in [('initial_bounds','initial_unopened_bounds_by_head'),('norm_divisor','norm_common_divisor'),
                                      ('common_scratch','common_scratch'),('private_scratch','compact_private_scratch'),
                                      ('paid_K_words_sha256','postdecision_original_K_words_in_ID_order_sha256'),
                                      ('paid_V_words_sha256','postdecision_original_V_words_in_ID_order_sha256')]:
                    assert details[source]==r[target]
                for h,(a,b) in enumerate(zip(fresh['heads'],r['heads'],strict=True)):
                    assert all(b[k]==v for k,v in a.items())
                    assert fresh['output_words'][h]==b['FP32_words_little_endian_hex']
                    assert ids_digest(addrs[f'head{h}_retained_order'])==a['retained_ID_order_sha256']
                out.append(dict(position=pos,criterion=kind,source_bill=charges,trace_sha256=fresh['trace_sha256'],
                                fresh_K_rows=len(captured[0].cache),fresh_V_rows=len(captured[1].cache),
                                ordered_words_sha256=[digest(bytes.fromhex(w)) for w in fresh['output_words']]))
            print(f'Paid four-bit original files and side streams checked at {layer}, {pos}',flush=True)
    return dict(layer=layer,capture=CAP_SHA,issued=len(out),calls=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('layer',type=int,choices=LAYERS)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.layer))
