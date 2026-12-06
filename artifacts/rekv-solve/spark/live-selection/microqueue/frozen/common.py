import sys,os
SRC=os.environ.get("REKV_DIRECTIONAL","/private/tmp/sufficient-work-kv-lean.6bJu7q/artifacts/rekv-solve/directional")
sys.path.insert(0,SRC)
sys.path.insert(0,SRC+"/../../../scripts")
import reader as R
import numpy as np
def inputs(pick=None):
    from types import SimpleNamespace
    x=SimpleNamespace(captures='/private/tmp/rekv-heldout-expanded',manifest_sha256='edbc9575d53c7d9a2960ac9c90010b26ff8b220b22699379a4770e3f2111793a',indices='' if pick is None else ','.join(map(str,pick)),prices=SRC+'/../split/expanded-bounded.jsonl.gz',all_offsets=False)
    for key in ['captures','manifest_sha256','prices']:setattr(x,key,os.environ.get('REKV_'+key.upper(),getattr(x,key)))
    return R.inputs(x)
