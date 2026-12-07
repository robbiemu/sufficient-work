"""A finite-BF16 common offset can defeat the ordinary binary64 dense audit."""
from decimal import Decimal as D, localcontext
import importlib.util
from pathlib import Path
import sys
import json
import os
os.environ["VECLIB_MAXIMUM_THREADS"]="1"
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np

here=Path(sys.argv[1]).resolve()
spec=importlib.util.spec_from_file_location("growing",here/"replay.py")
g=importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)
g.setup(here)
import coded_value_stream as wire

n=192
q=np.zeros((6,128))
q[:,0]=2.**60
q[:,1]=1.
k=np.zeros((n,128))
k[:,0]=2.**60
k[0,1]=128.
v=np.zeros_like(k)
v[0,0]=1.
cache=wire.WireCache(wire.cast_bf16(k),wire.cast_bf16(v),128)
out,bound,retry,extra=wire.decision(q,cache,n,.045)
logits=q@k.T/np.sqrt(128.)
w=np.exp(logits-logits.max(1)[:,None])
w/=w.sum(1)[:,None]
reference=w@v
rms=np.sqrt(w@np.einsum("ij,ij->i",v,v))
with localcontext() as ctx:
    ctx.prec=60
    e=D(128).sqrt().exp()
    exact=float(e/(e+n-1))
actual_error=abs(float(out[0,0])-exact)/np.sqrt(exact)
assert retry and actual_error<=bound[0] and np.all(bound<=.05)
try:
    g.receipt_output(out,bound,reference,rms)
except AssertionError:
    pass
else:
    raise AssertionError("Expected the ordinary dense audit to disagree")
print(json.dumps(dict(n=n,exact=exact,emitted=out[0,0],ordinary=reference[0,0],true_error=actual_error,
                      ordinary_error=np.linalg.norm(out-reference,axis=1)[0]/rms[0],bound=bound[0],
                      retry=retry,retry_bytes=extra)))
