"""Verify forced masks and the reduced staircase by direct enumeration."""
from random import Random

import fixed_loss
import frontier


def test():
    rng = Random(1224)
    cases = 0
    for n in range(1,10):
        for _ in range(15):
            a = [[[rng.randrange(9) for _ in range(2)] for _ in range(2)] for _ in range(n)]
            bits = {i:rng.randrange(2) for i in range(n) if rng.randrange(3)==0}
            out = fixed_loss.reduced(a,bits,lambda:None)
            pts = sorted(frontier.evaluate(a,x) for x in range(1<<n)
                         if all(x>>i&1==b for i,b in bits.items()))
            expect = []
            for p in pts:
                if not expect or p[1]<expect[-1][1]:
                    expect.append(p)
            assert [(b,v,int(m,16)) for b,v,m in out['deterministic']]==expect
            cases += 1
    print(cases,"forced-mask staircase comparisons passed")


if __name__=="__main__":
    test()
