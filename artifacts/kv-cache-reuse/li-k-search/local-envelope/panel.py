"""Run all preselected native methods on one explicitly pinned group-zero capture layer."""
import argparse
import json
from pathlib import Path

import numpy as np

import adaptive_closure
import all_keys
import closure
import packing
import progressive
import replay

HERE=Path(__file__).resolve().parent
PROGRAMS=('geometry.py','replay.py','closure.py','progressive.py','packing.py','adaptive_closure.py','all_keys.py','panel.py')


def write(path,obj):
    temp=path.with_suffix('.tmp')
    temp.write_text(json.dumps(obj,sort_keys=True,indent=2,allow_nan=False)+'\n')
    temp.replace(path)


def run(capture,expected,layer,output):
    if len(expected)!=64 or any(c not in '0123456789abcdef' for c in expected):raise ValueError('full lowercase SHA-256 required')
    if replay.sha(capture/'manifest.json')!=expected:raise ValueError('supplied manifest SHA-256 mismatch')
    manifest=json.loads((capture/'manifest.json').read_text())
    if (manifest['model'],manifest['revision'],manifest['head_dimension'],manifest['native_group_size'],
        manifest['kv_group'],manifest['query_heads'],manifest['layers'],manifest['dtype'])!=('Qwen/Qwen3-0.6B',
        'c1899de289a04d12100db370d81485cdf75e47ca',128,2,0,[0,1],[0,13,27],'bfloat16'):
        raise ValueError('capture geometry or model revision outside the fixed panel protocol')
    # This only selects the authenticated input hash for replay.load. The five
    # reader functions, packet decoders, gates and ordering rules stay identical.
    previous=replay.MANIFEST;replay.MANIFEST=expected
    try:
        a,_=replay.load(capture,layer)
        for key,shape in [('key_words',(16386,128)),('value_words',(16386,128)),('query_words',(4,2,128))]:
            if a[key].shape!=shape or a[key].dtype!=np.dtype('<u2'):raise ValueError(f'invalid {key} representation')
        if a['query_positions'].shape!=(4,) or a['query_positions'].dtype!=np.dtype('<u4'):raise ValueError('invalid positions')
        output.mkdir(parents=True,exist_ok=True)
        tag=f'{layer:02}'
        base={'capture_manifest_sha256':expected,'protocol_sha256':replay.sha(HERE/'panel-protocol.md'),
              'source_sha256':{f:replay.sha(HERE/f) for f in PROGRAMS}}
        steps=(('screen',replay.run_layer),('closure',closure.run),('progressive',progressive.run),
               ('packing',lambda root,l:packing.run(root,l,output/f'progressive-{tag}.json')),
               ('adaptive',adaptive_closure.run),('allkeys',all_keys.run))
        for name,program in steps:
            obj=dict(base);obj['script_sha256']=replay.sha(HERE/({'screen':'replay','adaptive':'adaptive_closure','allkeys':'all_keys'}.get(name,name)+'.py'))
            obj['result']=program(capture,layer)
            write(output/f'{name}-{tag}.json',obj)
    finally:
        replay.MANIFEST=previous


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--capture',type=Path,required=True);p.add_argument('--manifest-sha256',required=True)
    p.add_argument('--layer',type=int,choices=(0,13,27),required=True);p.add_argument('--output-dir',type=Path,required=True)
    a=p.parse_args();run(a.capture,a.manifest_sha256,a.layer,a.output_dir)
