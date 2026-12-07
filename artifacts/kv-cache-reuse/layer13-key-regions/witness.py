"""Two exact BF16 caches with one synopsis and opposite dense attention outputs."""
from __future__ import annotations

from decimal import Decimal, localcontext
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from region_screen import load, prepare
from paid_regions import Synopsis, run


def exact(witness):
    with localcontext() as ctx:
        ctx.prec = 64
        d = Decimal
        s=d(128).sqrt()
        # One plus and one minus value row.  The other visible values are zero.
        wa,wb=(d(60)/s).exp(),(d(68)/s).exp()
        # 63 of each exact sealed dummy row and 64 exact suffix rows.
        dummy=127*(-d(256)/s).exp()+63*(-d(128)/s).exp()
        Z=wa+wb+dummy
        target=(wa-wb)/Z
        rms=((wa+wb)/Z).sqrt()
        return dict(negative_target=str(target),positive_target=str(-target),
                    original_value_rms=str(rms), absolute_normalized=str(-target/rms))


def main():
    repo, work = [Path(a).resolve() for a in sys.argv[1:]]
    work.mkdir(exist_ok=True)
    packet = repo/"artifacts/kv-cache-reuse/growing-layer13"
    prepare(packet,work)
    loader=load("frozen_grow",packet/"replay.py")
    loader.setup(work)
    import check_mass_formats as fmt
    import hybrid_engine as e

    q=np.zeros((6,128)); q[:,:2]=[8.,-8.]
    K=np.zeros((128,128)); K[:2,:2]=[[7.5,0.],[8.5,0.]]
    K[2:65,:2]=[0.,32.]; K[65:,:2]=[16.,32.]
    switched=K.copy()
    switched[:2] = K[1::-1]
    tape, alt=Synopsis(np.full(128,4)),Synopsis(np.full(128,4))
    tape.append(K); alt.append(switched)
    assert tape.header==alt.header and tape.stream==alt.stream
    values=np.zeros((128,128)); values[:2,0]=[1.,-1.]
    tk=np.zeros((64,128)); tk[:,1]=32.
    tv=np.zeros((64,128))
    physical=fmt.DeflateCache()
    physical.append(e.words(K))
    typed=np.full(128,16,dtype=np.uint8)
    fields, cap=e.seal(values)
    resolved=run(q,tk,tv,fields,cap,tape,physical,values,typed)
    assert not resolved["closed"].any() and resolved["bound"].max() <= .05
    failure=exact(True)
    assert Decimal(failure["absolute_normalized"]) > Decimal(".05")
    v_equal=np.zeros((128,128)); v_equal[:,0]=1.
    tv[:,0]=1.
    fields,cap=e.seal(v_equal)
    constant=run(q,tk,tv,fields,cap,tape,physical,v_equal,typed)
    assert constant["closed"].all() and constant["bound"].max() <= .05
    assert np.max(np.abs(constant["out"][:,0]-1.))<1.e-12
    original=float(np.exp(q[0]@K.T/np.sqrt(128.)).sum())
    tail=float(np.exp(q[0]@tk.T/np.sqrt(128.)).sum())
    payload={
        "source":hashlib.sha256(tape.header+tape.stream).hexdigest(),
        "same_synopsis_bytes":tape.size, "disjoint_dense_acceptance_balls":failure,
        "native_scalar_inputs":"BF16 exact, embedded as the first two coordinates of width 128.",
        "guard_opens_ambiguous_key_tile":not resolved["closed"].any(),
        "ambiguous_max_issued_bound":float(resolved["bound"].max()),
        "constant_value_case":{"closed_pages":int(constant["closed"].sum()),
                               "unopened_mass":original/(original+tail),
                               "max_issued_bound":float(constant["bound"].max()),
                               "max_observed_error":float(np.max(np.abs(constant["out"][:,0]-1.)))},
    }
    (work/"witness.json").write_text(json.dumps(payload,indent=2)+"\n")
    print(json.dumps(payload,indent=2))


if __name__=="__main__":
    main()
