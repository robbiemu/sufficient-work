"""Compare the raw-read ID sets of the paired and conditioned 64K runs."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np

import conditional_hull as mod


def main(repo, raw, cfg, out):
    mod.configure(repo,cfg)
    serve=mod.walker.serve
    sets={}

    def audited(q,k,v,m,n,vmax,seed,payload,directory,issuer,gate):
        reader=mod.walker.Caps(payload,directory,len(q))
        result,proof=serve(q,k,v,m,n,vmax,seed,payload,directory,issuer,gate)
        sets[m,reader.mode]=np.fromiter(sorted(proof[-1]),dtype='<u4')
        return result,proof

    mod.walker.serve=audited
    with tempfile.TemporaryDirectory() as local:
        replay=Path(local)/'raw-set-replay.json'
        mod.main(argparse.Namespace(repo=repo,raw=raw,cfg=cfg,out=replay,
                                    lengths=[65536],external='all',modes=['frontier','conditional']))
    assert len(sets)==4
    receipt={}
    for m in (65024,65408):
        paired=sets[m,'frontier']; refined=sets[m,'conditional']
        assert np.array_equal(paired,refined)
        receipt[m]=dict(rows_including_suffix=len(paired),raw_id_sha256=mod.ph.prior.sha(paired.tobytes()))
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for name in ('repo','raw','cfg','out'):
        ap.add_argument(name,type=Path)
    main(**vars(ap.parse_args()))
