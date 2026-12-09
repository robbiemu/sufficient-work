"""Independently verify the exact-side inequalities for all scalar inversions visited."""
from collections import Counter
import ctypes as C
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

def load(name,path):
    spec=spec_from_file_location(name,path)
    obj=module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

audited=Path(sys.argv.pop(1)).resolve()
sys.path.insert(0,str(audited.parent))
load("reader_init",sys.argv[1])
replay=load("issuer_under_review",audited)
import gate
assert Path(gate.__file__).parent==audited.parent
c=C.CDLL(str(Path(__file__).parent/"scalars.dylib"))
c.budget_upper.argtypes=[C.c_ulong,C.c_ulong,C.c_double]
c.poisson_outer.argtypes=[C.c_double,C.c_double,C.c_double,C.c_int]
c.bennett_outer.argtypes=[C.c_double,C.c_double,C.c_double,C.c_double]
original_log,original_poisson,original_bennett=gate.logs,gate.poisson_out,gate.bennett_radius
counts=Counter()

def guard_log(bonus):
    result=original_log(bonus)
    eta=F(1,20)*(F(1,1610)+(F(9,320) if bonus else 0))
    for n,l in zip((6,12,4),result):
        ratio=n/eta
        assert c.budget_upper(ratio.numerator,ratio.denominator,l)
        counts['log']+=1
    return result

def guard_poisson(x,width,upper):
    mu=original_poisson(x,width,upper)
    assert c.poisson_outer(x,mu,width,upper), (x,mu,width,upper)
    counts['poisson']+=1
    return mu

def guard_bennett(s,b,width):
    r=original_bennett(s,b,width)
    assert c.bennett_outer(s,b,r,width)
    counts['bennett']+=1
    return r

gate.logs,gate.poisson_out,gate.bennett_radius=guard_log,guard_poisson,guard_bennett
replay.main()
assert counts==dict(log=894,poisson=1192,bennett=298)
print(dict(counts))
