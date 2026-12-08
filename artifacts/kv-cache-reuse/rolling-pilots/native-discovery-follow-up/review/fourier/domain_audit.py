"""Independent disabled snapshot and actual call to both branches of select_or_dense."""
from pathlib import Path
import argparse
import hashlib
import json
import struct
import sys
import tempfile

import numpy as np
BASE=Path(__file__).parent
sys.path.insert(0,str(BASE/'frozen'))
sys.path.insert(0,str(BASE/'domain'))
import guarded as g
import native_input as ni


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('enabled',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    m=8192;n=m+64
    refs=json.loads((BASE/'domain/disabled.json').read_bytes())
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td);root=tmp/'pub'; raw=tmp/'raw'; case=raw/'constant-keys';case.mkdir(parents=True)
        k=np.zeros((n,1,128),dtype='<u2');v=k.copy();q=np.zeros((1,4,128),dtype='<u2')
        q[0,:,0]=0x3f80
        v[::2,0,16]=0x3f80;v[1::2,0,16]=0xbf80
        np.savez(case/'layer_17.npz',k=k,q=q,v=v,query_positions=np.asarray([n-1],dtype=int))
        key=ni.native(k[:m,0]);qr=ni.native(q[0]);positive_ext=np.repeat(np.eye(128)[:,None],4,axis=1)
        get=ni.publisher_input
        try:
            ni.publisher_input=lambda phase:(key,np.arange(m),qr,positive_ext)
            pub=g.build_phase(root,0,m)
        finally:ni.publisher_input=get
        assert pub==refs['publication']
        d=root/'physical-7000-0'
        assert set(p.name for p in d.iterdir())=={'run0.bin'}
        assert struct.unpack('<4Q', (d/'run0.bin').read_bytes()[:32])==(0,m,g.f.POSITIONS[0],2**64-1)
        (root/f'norm-{m}.bin').write_bytes(struct.pack('<d',1.)+bytes(120))
        oldraw,oldhistory=g.f.RAW,g.f.HISTORY
        try:
            g.f.RAW=raw;g.f.HISTORY=case.name
            disabled=g.select_or_dense(root,0,0,[65536]*4)
        finally:g.f.RAW,g.f.HISTORY=oldraw,oldhistory
        assert disabled==refs['dense_completion']
        assert disabled['output_sha256']==hashlib.sha256(bytes(4*128*4)).hexdigest()
        assert disabled['query_K']==128+n*256 and disabled['query_V']==n*256 and disabled['norm_B']==128
    calls=[]
    orig=g.r.buy
    def record(path,n=None):
        data,paid=orig(path,n)
        calls.append([str(path.relative_to(args.enabled)),paid])
        return data,paid
    try:
        g.r.buy=record
        positive=g.select_or_dense(args.enabled,0,0,[65536]*4)
    finally:g.r.buy=orig
    assert positive==json.loads((args.enabled/'cold.json').read_bytes())
    assert sum(1 for p,_ in calls if p.endswith('run0.bin'))==1
    assert sum(v for _,v in calls)==819072+128
    result=dict(enabled_descriptor_physical_read_count=1,enabled_paid_lines_by_file=calls,
                enabled_word_sha256=positive['output_sha256'],disabled_publication=pub,
                disabled_completion=disabled,disabled_true_original_RMS=0.)
    args.out.write_text(json.dumps(result,indent=2)+'\n')
    print('published',pub,'disabled_K,V',disabled['query_K'],disabled['query_V'])
if __name__=='__main__':
    main()
