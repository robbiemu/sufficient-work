"""Signed supports, nonmaximal paid origin, threshold ties and lattice exits."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(sys.argv[1])))
from bounds import Access, Bounds
from calibrate import BASE, PHASE, PHASES
from dyadic_index import Writer, up16
from inputs import iv
from issue import exact_event
from split_control import _dots

assert __debug__
getcontext().prec = 70
base = np.zeros(1, BASE)
base["basis"] = np.eye(128, dtype="i2")*4096
base["bits"] = np.array([2,4])[:,None]
phases = np.zeros(len(PHASES), PHASE)
phases["g"] = 1
phases["pi"] = .125
phases["a"][:,:,0] = [1,-1,1,-1]
target = PHASES[0]
bank = base.tobytes() + phases.tobytes()
w = Writer(192,bank,(target,))
keys = np.zeros((192,128),"<f4")
keys[1:64,0] = -.75
keys[64:128,0] = 1.75
keys[1:128,1] = np.arange(127)%5/16
words = (keys.view("<u4") >> 16).astype("<u2")
assert np.array_equal((words.astype("<u4") << 16).view("<f4"), keys)
w.append(words,words)
q = np.zeros((4,128))
q[:,0] = [5., -3., -1., 2.]
q[:,1] = [0., .5, .25, -1.]
a = Access(w)
origins = np.zeros(4,dtype=object)
box = Bounds(a,q,origins,target)
negative = int((w.nodes[target][:w.m//w.width,4:]<0).sum())
assert negative > 0
ids = np.arange(1,w.m)
dot = q @ keys[ids].T
truth = np.array([float((D(float(t))/D(128).sqrt()).exp()) for t in dot.flat]).reshape(dot.shape)
assert np.all((truth.min(axis=1)<1.) & (truth.max(axis=1)>1.))
def check(l,h):
    assert np.all(l<=np.nextafter(truth,-np.inf)) and np.all(h>=np.nextafter(truth,np.inf))
check(box.lo[:,ids//w.width],box.hi[:,ids//w.width])
prev = None
for stage in range(2):
    prev, low, high = box.refine(ids,stage,prev)
    check(low,high)
for subset in (np.array([3,8,8,10]),np.array([0,1,3,10]),np.array([8,9])):
    assert np.array_equal(a.keys(subset),words[subset])
assert a.key_rows.tolist()==[0,1,3,8,9,10]
# Monotone per request. A later gather may start below the previous one.
test = Access(w)
try:
    test.keys(np.array([3,1]))
except AssertionError:
    assert not len(test.key_rows)
else:
    raise AssertionError("unordered gather bypassed the input contract")
for subset in (np.array([],dtype="i8"),np.array([8]),np.arange(w.n),np.repeat(np.arange(w.n),2)):
    assert np.array_equal(a.keys(subset),words[subset])
assert np.array_equal(a.key_rows,np.arange(w.n))
for x in [-65000.75,-1.0006,-.000000001,1.0001,65000.75]:
    high = up16(np.array([x]))[0]
    assert float(high)>=x and float(np.nextafter(high,np.float16(-np.inf))) < x
for delta, expected in [(0,True),(1<<266,True),(-(1<<266),False)]:
    assert exact_event(delta,F(2),F(1,2),F(1,2),384)==expected
near = F(1,2)+F(1,2**60)
assert float(near)==.5 and not exact_event(0,F(2),near,near,384)
for extreme in (False,True):
    probe = words[:4].copy()
    if extreme:
        probe[0,0:2] = [1,0xff7f]  # force exact fallback from the short lattice
    ref = (probe.astype("<u4") << 16).view("<f4").astype(float)
    dots = next(iv.iter_bf16_dots(q,ref))[1]
    assert np.array_equal(_dots(iv,q,probe),dots)
print(json.dumps(dict(negative_supports=negative, min_weight=truth.min(), max_weight=truth.max(),
                      signed_cells=truth.size*3, unordered_rejected=True, staged_rows=len(a.key_rows), lattice_controls=2, near_tie_rejected=True),
                 sort_keys=True))
