"""Exercise ties, retirements without invalidations, reactivation, and repair holes."""
from collections import Counter
import numpy as np

from refresh import Tape, source


def mask(*heads):
    active = np.zeros(6, dtype=bool)
    active[list(heads)] = True
    return active


def prove_equivalence():
    rng = np.random.default_rng(1591)
    a, b = (rng.integers(0, 6, size=(6, 131)).astype(float) for _ in range(2))
    a[3] = b[3] = 0.
    a[2] = a[1]
    b[2] = b[1]
    yt = z = np.ones(6)
    tapes = [Tape(a,b,style,Counter()) for style in ("full", "eager", "stream")]
    initial = mask(0,1,2,3,4,5)
    for r in tapes:
        r.initialize(a.shape[1],initial,yt,z,True)
    prior = initial
    for active, take in [(mask(0,1,2,4,5),5),(mask(0,1,4,5),7),(mask(1,4),9),
                         (mask(0,2,4),8),(mask(0,4),7),(mask(4),15)]:
        chosen = []
        for r in tapes:
            ids = r.current_ids()
            expected = source.order_score(ids,active,yt,z,a,b)
            changed = r.retire(active,yt,z)
            if np.array_equal(prior,initial) and r.variant!="full":
                assert changed==0
            assert np.array_equal(r.current_order(),expected)
            p=r.pick(take)
            assert np.array_equal(p,expected[:take])
            chosen.append(p)
            r.commit(p)
        assert all(np.array_equal(chosen[0], x) for x in chosen[1:])
        prior = active
    assert all(r.stats["reactivation_full"]==1 for r in tapes)
    full,eager,tape=tapes
    for actual in (mask(4),mask(0,4),mask(1,2)):
        expected=source.order_score(tape.current_ids(),actual,yt,z,a,b)[:7]
        selected=tape.repair(7,actual,yt,z)
        assert np.array_equal(selected,expected)
        tape.commit(selected)
        tape.holes=True
        expected=source.order_score(tape.current_ids(),mask(4),yt,z,a,b)[:4]
        picked=tape.pick(4)
        assert np.array_equal(picked,expected)
        tape.commit(picked)
    print("Stable ties, zero-invalidation retirements, reactivation fallback and repair holes verified.")


if __name__=="__main__":
    prove_equivalence()
