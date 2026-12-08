"""Replay the independent development, mixed-value, terminal and index audit receipts."""
import argparse
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('repo','raw','development_raw','holdout','index','output'):
        parser.add_argument(key,type=Path)
    a=parser.parse_args()
    repo,raw,dev,holdout,index,out=(getattr(a,k).resolve() for k in ('repo','raw','development_raw','holdout','index','output'))
    here=Path(__file__).resolve().parent
    if here==out:
        parser.error('choose a separate output directory to preserve the reference receipts')
    out.mkdir(exist_ok=True,parents=True)
    packet=repo/'artifacts/kv-cache-reuse/rolling-generalization'
    def check(script, args, name):
        dest=out/name
        args=[str(dest) if value is None else str(value) for value in args]
        subprocess.run([sys.executable,'-B',str(here/script),*args],check=True)
        assert json.loads(dest.read_bytes())==json.loads((here/name).read_bytes()), name
        print('Matched',name,flush=True)
    check('audit_development.py',[packet,None],'development-audit.json')
    cases=[('qwen2-16k','qwen2','pg19-16384',4,1,127),('qwen2-ruler-16k','qwen2','ruler-16384',3,0,255),
           ('qwen3-32k','qwen3','pg19-32768',10,5,16),('qwen3-32k-tagged','qwen3','pg19-32768',0,3,0),
           ('smollm3-64k','smollm3','pg19-65536',11,3,383)]
    for name,model,case,layer,group,offset in cases:
        data=raw/model/case
        receipt=holdout/f'{model}-{case}-L{layer:02d}.json.gz'
        check('audit_native.py',[repo,out,data,receipt,None,layer,group,offset],f'{name}-replay.json')
    case='pg19-test-30312-32768'
    check('audit_native.py',[repo,out,dev/case,packet/'development'/f'{case}-L00.json.gz',None,0,0,16],
          'development-replay.json')
    check('audit_retries.py',[repo,out,None],'retry-audit.json')
    for name,model,case,layer in [('ruler-16k','qwen2','ruler-16384',13),('smollm3-64k','smollm3','pg19-65536',17)]:
        archive=raw/model/case/f'layer_{layer:02d}.npz'
        record=index/'rows'/model/case/f'layer_{layer:02d}.json.gz'
        check('audit_index_sample.py',[repo,out,archive,record,None],f'index-{name}-audit.json')
    check('audit_index_frontier.py',[repo,out,raw/'smollm3/pg19-65536/layer_17.npz',index,out/'index-smollm3-64k-audit.json',None],
          'index-smollm3-64k-frontier.json')


if __name__=='__main__':
    main()
