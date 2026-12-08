"""Independent fixtures for the early abstention and grant-ratio boundaries."""
import importlib.util
from fractions import Fraction as F
from pathlib import Path
import sys

import numpy as np


def load(name, path):
    spec = importlib.util.spec_from_file_location(name,path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


here = Path(__file__).parent
pack = Path.cwd() / "artifacts/kv-cache-reuse/rolling-pilots"
sys.path.insert(0,str(pack/"progressive-prefix"))
import progressive_rows as p
import kv_cert_intervals as iv

old = load("original_candidate",here/"candidate-pinned.py")
gate = load("word_gate",pack/"directed-sampled-output/gate.py")
old.gate,old.iv,gate.logs = gate,iv,old.budgets
grid = gate.exact_grid(p.GRID)

# A fixed positive-probability event has all 10,000 true marks in the
# interior of (2^-42,2^-41).  All rows enter at zero; none is heavy at 40.
# A native scale example has q and the retained keys supported on BF16
# coordinate 0, with dot -320; light weight exp(-320/sqrt(128)) > 2^-41.
k = 10000
q,klo,khi = np.zeros((1,128)),np.zeros((1,128)),np.zeros((1,128))
q[0,0] = 1
klo[0,0],khi[0,0]=-320,0
wlo,whi = iv.exp_bounds(*iv.scores(q,klo))
assert 2.**-41 < wlo[0,0] < whi[0,0] < grid[0][40]
dlo = float(iv.positive_sum_bounds(np.r_[1.,np.full(k,wlo[0,0])])[0])
dhi = float(iv.positive_sum_bounds(np.r_[1.,np.full(k,whi[0,0])])[1])
# Unit vector values have one nonzero coordinate. The 1-D gate is its
# scalar specialization; center, norm and estimator are exactly one.
r,_ = gate.check(40,grid,1.,(np.ones(1),np.ones(1)),np.ones((1,1)),
                 np.ones((k,1)),np.zeros(k,dtype=int),np.full(k,3*2.**-43),
                 np.ones(1,np.float32),18)
x = np.ones(1,np.float32)
allow = old.allowed_mass(r,x,1.,(dlo,dhi))
upper_allow = F(1,20) * F(dhi)
assert upper_allow < F(1,16) < allow
assert F(r["Q_lower"]) > F(dhi)
r["Q_lower"] = min(r["Q_lower"],dhi)
clamp = old.allowed_mass(r,x,1.,(dlo,dhi))
assert clamp <= upper_allow
print("early cutoff, original allowance, corrected allowance",float(upper_allow),float(allow),float(clamp))

# The loose retained upper in the grant-profile denominator can overstate
# retained scale. Every omitted region still has mass below the paid pivot.
grant_ratio = F(1,2)/(200 + F(1,2)+1)
true_ratio = F(1,2)/(1+F(1,2)+1)
assert grant_ratio < F(1,100) < true_ratio
print("granted ranking ratio, actual omitted original fraction",float(grant_ratio),float(true_ratio))
