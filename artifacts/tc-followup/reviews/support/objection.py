"""Reproduce a direct-call precision failure in the pinned screen.py."""
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "probes"))
from screen import Gram, weights


assert __debug__
I = [[int(i == j) for i in range(4)] for j in range(4)]
obs = Gram([[0]*4]*64, [0]*64, I, Q(1, 1024))
first, second = range(16), range(1, 17)
v = (141.0, 141.0, 112.8)
x, y, z = exact = tuple(map(Q, v))
assert x == y and z/x - Q(4, 5) == -Q(1, 49609964645253120)
assert x*y > z*z > 0

# Set visible candidate rows 0 and 16 to (3X+Y)/2 and (X+3Y)/2.
# The two centered weightings then recover X and Y for any vectors X,Y.
c, d = weights(first, second)
assert (3*c[0] + c[16], c[0] + 3*c[16]) == (2, 0)
assert (3*d[0] + d[16], d[0] + 3*d[16]) == (0, 2)
raw = obs.decide(first, second, v)
safe = obs.decide(first, second, exact)
assert safe["box"] == "adverse"
assert obs.support(c, d, Q(1), exact) == Q(4, 5)*z - Q(16, 25)*x < 0
print("cosine minus target", z/x - Q(4, 5))
print("rational visible", safe["box"], obs.support(c, d, Q(1), exact))
print("binary64 visible", raw["box"], raw.get("bound"))
assert raw["box"] == "guaranteed" and raw["bound"] > 0
