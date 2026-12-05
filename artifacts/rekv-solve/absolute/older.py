"""Previously frozen centroid reader on the same deeper panel."""
from types import SimpleNamespace
from pathlib import Path
import json
import drift
from drift import compact,centered,extension
centered.CenterReader=extension.Alternatives
compact.heldout=drift.deep

def run():
    args=SimpleNamespace(heldout=Path('/private/tmp/rekv-heldout-deeper'),early=False,
        codec=False,audit=True,variant=['a35'])
    for ident,d,_ in compact.groups(args):
        compact.compact(d);centered.prepare(d)
        row=dict(**ident,packed=d.packed,plain=compact.plain_cost(d),audit=d.reference is not None,
                 methods={m:centered.run(d,m,4) for m in ('fixed','observed','center25')})
        extension.add_values(row,d)
        print(json.dumps(row,allow_nan=False),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('verification requires assertions')
    run()
