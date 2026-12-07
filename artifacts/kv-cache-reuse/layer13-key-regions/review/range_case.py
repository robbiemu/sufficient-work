"""A finite BF16, positive-RMS case outside the represented shifted-weight range."""
import json
from pathlib import Path
import sys

import numpy as np


def check(repo,packet,work):
    work.mkdir(parents=True,exist_ok=True)
    sys.path.insert(0,str(packet/'stream-extension'))
    import region_screen as harness
    import paid_regions as paid
    base=repo/'artifacts/kv-cache-reuse/growing-layer13'
    harness.prepare(base,work)
    harness.load('frozen_grow',base/'replay.py').setup(work)
    import check_mass_formats as fmt
    import hybrid_engine as e
    # The exact common attention output is 1 in every coordinate, independent of scores.
    q = np.ones((6,128))
    k = np.full((128,128),128.)
    suffix = np.zeros((64,128))
    value = np.ones((128,128))
    cache = fmt.DeflateCache()
    cache.append(e.words(k))
    synopsis = paid.Synopsis(paid.widths_for(k,q,4,True))
    synopsis.append(k)
    fields,cap=e.seal(value)
    with np.errstate(all='ignore'):
        try:
            paid.run(q,suffix,value[:64],fields,cap,synopsis,cache,value,
                     np.full(128,16,np.uint8),np.array([0]),.125)
        except (ArithmeticError,ValueError,AssertionError) as ex:
            return dict(prefix_constant_key=128,suffix_constant_key=0,query_coordinate=1,
                        value_coordinate=1,exact_output_coordinate=1,rows=192,
                        exception=type(ex).__name__,message=str(ex))
    raise AssertionError('the frozen unrepresentable-weight case unexpectedly completed')


if __name__=='__main__':
    repo,packet,work=map(Path,sys.argv[1:])
    result=check(repo.resolve(),packet.resolve(),work.resolve())
    (work/'range.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
