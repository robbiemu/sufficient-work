import math

import numpy as np

import paid

q = np.ones((1, paid.D))
slots = list(range(16))
stored = [0x7180, 0x4040, 0xF180]  # +2^100, +3, -2^100 as finite BF16
probe = np.zeros((paid.PAGE+1, paid.D), dtype="<u2")
probe[-1,0] = 0x4000               # Tail score 2 before common scaling.
for a in slots:
    for b in slots:
        for c in slots:
            if len({a,b,c}) < 3:
                continue
            probe[0] = 0
            probe[0,[a,b,c]] = stored
            numeric = paid.prior.decode(probe)
            dense = q @ numeric.T / math.sqrt(paid.D)
            if dense[0,0] < dense[0,-1]:
                break
        else:
            continue
        break
    else:
        continue
    break
else:
    raise AssertionError("did not find a rounded cancellation on this BLAS")
writer = paid.SplitWriter(paid.old.load_producer(paid.P))
writer.advance(probe,np.full_like(probe,0x3F80),paid.PAGE)
keys = paid.SplitKeys(paid.SplitReader(writer,q),probe[paid.PAGE:])
shift, bounded, winners = keys.pivot()
dots = next(paid.prior.exact_dots(q,numeric))[1]
assert dots.argmax(1).tolist() == winners == [0]
assert dense.argmax(1).tolist() == [paid.PAGE]
assert not np.array_equal(shift,dense.max(1))
print("positions", [a,b,c], "exact integer winner", winners, "nominal pivot",
      shift.tolist(), "dense nominal max", dense.max(1).tolist())
