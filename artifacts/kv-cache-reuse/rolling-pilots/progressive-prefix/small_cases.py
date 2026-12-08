import math
from pathlib import Path
import numpy as np
from audit import D, PAGE, ROW, GRID, subject, prior, ref, codec_audit

producer = subject.load_producer(Path(__file__).resolve().with_name("row_reader.py"))

# All words are finite, but the wide middle bin preserves nearly the
# entire positive BF16 range, making this page larger than BF16.
keys = np.zeros((PAGE,D),dtype="<u2")
keys[0] = 0xff7f
keys[1] = 0x7f7f
values = np.zeros_like(keys)
writer = subject.Writer(producer)
packet = writer.advance(keys,values,PAGE)
codec_audit(writer,keys,PAGE)
print("finite expansion boundary",packet["index_and_backing_B"],PAGE*ROW,writer.offsets)

# Finite-score case with positive value energy confined to the very
# low weight pool. No weighted value reaches the available test grid.
keys = np.full((PAGE+64,D),0x3f80,dtype="<u2")
keys[PAGE] = 0x4100  # BF16 8; scaled pivot is 8 sqrt(D).
values = np.zeros_like(keys)
values[:PAGE] = 0x3f80
q = np.ones((1,D))
writer = subject.Writer(producer)
writer.advance(keys,values,PAGE)
reader = subject.Reader(writer,q)
exact = subject.Keys(reader,keys[PAGE:])
shift,pivot_lower,winners = exact.pivot()
marks = ref.ClockForest(ref.dyadic_roots(PAGE),0).complete(PAGE)
largest = math.exp(math.sqrt(D)-shift[0]) / marks.min()
assert largest < GRID[-1]
assert writer.offsets == [0,0]
try:
    subject.adaptive(exact,values,0,shift,pivot_lower,writer.vmax)
except AssertionError as err:
    assert str(err) == "This pinned experiment expects a sparse stop in all heads."
else:
    raise AssertionError("Expected to require exact fallback")
print("finite fallback boundary",largest,float(GRID[-1]),float(shift[0]),writer.offsets)
