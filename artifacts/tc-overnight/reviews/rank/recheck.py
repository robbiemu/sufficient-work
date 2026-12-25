"""Exercise the corrected reference gate on independent boundary cases."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import runpy

module = Path('artifacts/tc-overnight/t/theory/pilot_direction.py')
assert sha256(module.read_bytes()).hexdigest() == '33a69e0c9f6eeb320a3531f84dcaf6e6edf6042caca525d85b157d75dac83667'
gate = runpy.run_path(str(module))['gate']
c = Q(4,5)
h = [(1,), (1,), (Q(13,20),), (Q(7,4),), (-Q(19,10),)]
options = [Q(11,20), Q(1), Q(19,10)]
args = (h, (1,0), [0,1], {0:Q(1,100),1:Q(1,100)}, c)
assert all(gate(*args,scales=[z]) < 0 for z in options)
result = gate(*args,scales=options)
assert result > 0
print('corrected independent-scale gate minimum margin',result)
# p=0 with all candidates identical. Full-pool pilots at zero and negative
# t have p != 0 in the next two checks.
assert gate([(1,), (1,)], (1,0), [0], {0:0}, c) is None
assert gate([(0,1), (0,-2)], (1,0,0), [0], {0:0,1:0}, c) is None
assert gate([(-1,), (-5,)], (1,0), [0], {0:0,1:0}, c) is None
# For beta=t with a=0 the unread row never wins. With a>0 and the
# same beta the possible unbounded winner invalidates the assurance.
for a in (0,1):
    result = gate([(1,0), (a,1),(-1,0)], (1,0,1), [0], {0:Q(0)}, c)
    assert (result is None) == (a==1)
# Exact tied score with lower ID pilot. The proof uses a weak envelope
# and may prudently fail this case although a true exchange is impossible.
res = gate([(1,), (2,), (-1,)], (1,0), [0], {0:Q(0)}, c)
assert res < 0
print('zero contrast, full-pool cutoffs, equal-beta and exact tied envelope checks passed')
