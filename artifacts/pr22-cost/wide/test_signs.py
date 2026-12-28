"""Sign checks on both sides of zero for the target and the decoded product."""
import sys

import numpy as np

from norm_split import CheckedEngine


def check(lib):
    cases = 0
    for k,low in [(16,0),(18944,-32),(18944,-51)]:
        # The third coordinate controls the digit width without changing
        # either product. Within a tile only one pair per task is nonzero.
        w = np.zeros((64,k),np.float32)
        w[0,:2] = (8,1)
        for direction in (-1,1):
            x = np.zeros_like(w)
            x[0,:2] = (1,-7.5)
            x[32,0] = 1
            if low:
                x[[0,32],2] = 2.**low
            x *= direction
            for route in ("compact","repair"):
                e = CheckedEngine(lib,None,route)
                a,b = e.weights(w),e.inputs(x)
                bounds,_ = e.run(a,b,"bounds")
                got,stats = e.run(a,b)
                assert stats["route"]==("dyadic" if low==-51 else route)
                for j,(target,code) in enumerate(((1<<47,-8),(8<<48,889))):
                    index = 32*j
                    target *= direction
                    # Nearest-even W4 codes are [7,1] under both recipes.
                    # The active A8 pairs are [17,-127] and [127,0]
                    # before flipping. Units below are 2^-48 for products.
                    for q,peak in enumerate((7,8)):
                        assert tuple(a.words[q,0,:2])==(7,1)
                        signed = int(a.words[q,0].astype(np.int32) @ b.words[0,index].astype(np.int32))
                        assert signed==code*direction
                        sw = int(float(np.float16(8/peak))*(1<<24))
                        sx = int(float(np.float16((7.5 if j==0 else 1)/127))*(1<<24))
                        decoded = signed*sw*sx
                        assert int(a.units[q,0])==sw and int(b.units[0,index])==sx
                        ticks = (target-decoded)**2 << 436
                        assert got[0][q][j]==(ticks,0)
                        center,radius = bounds[0][q][j]
                        assert center-radius<=ticks<=center+radius
                        # Reversing exactly one term is observable even in
                        # the interval result. Reversing both is immaterial.
                        assert abs(((target+decoded)**2<<436)-center)>radius
                        cases += 1
    print(cases,"signed exact and bounded cells verified")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(sys.argv[1])
