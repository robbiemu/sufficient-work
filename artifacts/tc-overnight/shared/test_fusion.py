"""Direct joint-vs-separate checks of the new combination rules."""
from fractions import Fraction as F
from itertools import product
from random import Random

import numpy as np

import frontier as fr
import fused_rank
import fusion


def test():
    x = np.zeros((896,64))
    x[:64] = np.eye(64)
    a = np.zeros((128,896))
    h = a.copy()
    a[0,0] = a[64,1] = 1
    h[[0,64],-1] = 1
    assert fused_rank.stack([(a[:64],h[:64]),(a[64:],h[64:])],x)["certified"]
    assert not fused_rank.stack([(a[:64],h[:64]),(a[:64],h[:64])],x)["certified"]
    print("separate consumers with dependent and independent responses")
    rng = Random(123)
    count = 0
    for _ in range(100):
        banks = []
        for j in range(rng.randrange(1,6)):
            choices = [{arm:[(rng.randrange(21),rng.randrange(21),(arm,z)) for z in range(2)]
                        for arm in ("00","11")} for _ in range(rng.randrange(1,4))]
            curves = {}
            for pol in fusion.POLICIES:
                rows = []
                for combo in product(*[r["00"]+r["11"] for r in choices]):
                    if pol=="fused" and len({t[2][0] for t in combo})!=1:
                        continue
                    rows.append((sum(z[0] for z in combo),sum(z[1] for z in combo)))
                ans = []
                for b,a in sorted(rows):
                    if not ans or a<ans[-1][1]:
                        ans.append((b,a))
                curves[pol] = fusion.compose(choices,pol=="fused")[0]
                assert ans==[z[:2] for z in curves[pol]]
            banks.append(dict(curves=curves))
        for pol in fusion.POLICIES:
            parts = fusion.structure(banks,pol)
            trial = fusion.solve(banks,pol)
            combos = [(sum(z[0] for z in p),sum(z[1] for z in p))
                      for p in product(*[x[1] for x in parts])]
            expect = []
            for b,a in sorted(combos):
                if not expect or a<expect[-1][1]:
                    expect.append((b,a))
            saved = fusion.jm.decode(trial["deterministic"])
            assert expect==[p[:2] for p in saved]
            assert fr.hull(expect)==[p[:2] for p in fusion.jm.decode(trial["expected"])]
            for kw in (dict(memory=0),dict(work=0)):
                assert fusion.exact(parts,**kw)[0] is None
            count += 1
    print("global deterministic and mean curves",count,"cap controls",2*count)


if __name__=="__main__":
    test()
