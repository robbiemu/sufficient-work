from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import inf, nextafter
from pathlib import Path
import sys

import numpy as np

repo, work = (Path(p).resolve() for p in sys.argv[1:])
packet = repo / 'artifacts/kv-cache-reuse/rolling-generalization'
sys.path.insert(0, str(packet / 'audit'))
from audit_native import setup, words
from audit_retries import ActualSplit

setup(repo, work)
sys.path.insert(0, str(packet))
import replay
import coded_value_stream as stream
import check_mass_formats as fmt
from split_values import SplitValues

replay.modules(repo, work)
v = np.zeros((192, 128))
k = np.zeros_like(v)
q = np.zeros((2, 128))
v[0, 0], k[0, 0], q[0, 0] = 7, -128, 8
qw, kw, vw = map(words, (q, k, v))
keys = fmt.DeflateCache()
keys.append(kw[:128])
tape = SplitValues(.049, compress=True)
tape.append(vw[:128])
wire = ActualSplit(keys, tape, kw[128:], vw[128:])
out, bound, exact, _ = stream.decision(q, wire, 192, .049)
assert not exact and np.all(out[0] == 0) and np.all(out[1, 1:] == 0)
assert abs(out[1, 0] - 7 / 192) < 1.e-14
with localcontext() as ctx:
    ctx.prec = 80
    w = (-Decimal(1024) / Decimal(128).sqrt()).exp()
    first_relative = (w / (w + 191)).sqrt()
    second_relative = abs(Decimal(float(out[1, 0])) - Decimal(7) / 192) / (Decimal(7) / Decimal(192).sqrt())
    assert first_relative < Decimal(float(bound[0])) <= Decimal(1)/20
    assert second_relative < Decimal(float(bound[1])) <= Decimal(1)/20
print('complete signal alternative, outputs', *out[:, 0], 'bounds', *bound, 'relative', first_relative, second_relative)
rows, _ = replay.group_trial(qw[None], kw, vw, np.array([191]), [0], ['spectral-rolling'], 0)
trial = rows[0]['arms']['spectral-rolling']
assert trial['fallback'] and not trial['exact_score_retry'] and not trial['terminal_uncertified']
assert trial['output_sha256'] == sha256(out.astype('<f8').tobytes()).hexdigest()
print('group certified', trial['output_sha256'], 'paid retry bytes', trial['bill']['fallback_read'])

t = .05
assert (F(t) + F(nextafter(t, -inf))) / 2 == F(1, 20) - F(1, 1441151880758558720)
assert F(nextafter(.049, -inf)) < F(49, 1000) < F(.049)

def cap(weights):
    return abs(weights[0] - weights[1]) / 8

assert cap((F(3,4), F(1,4))) == F(1,16) < 2 * F(49,1000)
assert cap((F(31,32), F(1,32))) == F(15,128) > 2 * F(49,1000)
assert (1 + F(7,8) * (F(3,4)-F(1,4))) / 2 == F(23,32)
