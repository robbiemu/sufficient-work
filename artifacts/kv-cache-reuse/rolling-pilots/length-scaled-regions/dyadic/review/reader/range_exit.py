"""Probe a raised-grid overflow before any mark or prefix read."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
import traceback
import numpy as np

packet = Path(sys.argv[1])
sys.path.insert(0,str(packet))
from issue import Run
from dyadic_index import Writer

assert __debug__
code = hashlib.sha256((packet/"issue.py").read_bytes()).hexdigest()
q = np.zeros((4,128))
q[:,:2] = [8000,20]
k = np.zeros((4160,128),"<u2")
k[np.r_[0,4096:4160],:2] = 0xbf80
v = np.full_like(k,0x3f80)
writer = Writer(len(k),(packet/"prefill-bank.bin").read_bytes(),(65215,))
writer.append(k,v)
assert writer.disabled is None and writer.width==4
try:
    r = Run(writer,q,65215,123)
except OverflowError as err:
    # Optional reproduction on the earlier source revision.
    assert code=="c3d83ce909151b04b73a798ed2add078f85aa2855a7f711b902dba5ee513ef33"
    assert any("np.asarray(self.grid" in line.line for line in traceback.extract_tb(err.__traceback__))
    print(json.dumps(dict(issue=code, exception=type(err).__name__, grid_cast=True),sort_keys=True))
    sys.exit(0)
assert not r.log["issued"] and r.log["dense_reason"]=="grid range"
assert all(g[0] > Fraction(sys.float_info.max) for g in r.grid)
try:
    np.asarray(r.grid,dtype=float)
except OverflowError:
    pass
else:
    raise AssertionError("expected overflowing first threshold")
cost = r.log["traffic"]
assert r.log["random"]["random_bits"]==0 and cost["code_requests"]==[0,0]
assert r.log["sunk"]["K_B"]==68736+65*256
assert cost["K_B"]==68736+4160*256 and cost["V_B"]==4160*256
assert cost["norm_B"]==128 and cost["key_rows"]==cost["value_rows"]==4160
assert r.output.tobytes()==np.ones((4,128),"<f4").tobytes()
print(json.dumps(dict(issue=code, grid_cast=True, exit=r.log["dense_reason"],
                      K_B=cost["K_B"], V_B=cost["V_B"], norm_B=cost["norm_B"],
                      sunk_index_B=68736, source_bits=0, exact_words=r.output.size),sort_keys=True))
