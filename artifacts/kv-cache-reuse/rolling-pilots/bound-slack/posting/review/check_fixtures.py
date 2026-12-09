from decimal import Decimal, localcontext
from pathlib import Path
import json
import numpy as np
import sys

sys.path.insert(0, str(Path.cwd()/"artifacts/kv-cache-reuse/rolling-generalization/index"))
import replay_index as archive


def exact_native_example():
    hq = np.array([(8,-1,1),(8,0,1),(8,1,0),(8,2,-1)],dtype="int64")
    hots = np.array([7,37,215,3233,4049])
    keys = np.zeros((4096,3),dtype="int64")
    keys[:,0] = -128
    keys[hots,0] = 0
    keys[:,1] = np.where(np.arange(4096)%2,1,-1)
    keys[:,2] = np.where(np.arange(4096)%3,1,-1)
    mk = archive.ClockForest([(0,4096)],[20261208,237]).complete(4096)
    scores = hq@keys.T
    piv = np.maximum(0,scores.max(1))
    union = set()
    with localcontext() as ctx:
        ctx.prec = 85
        rms = Decimal(128).sqrt()
        root_two_log = Decimal(2).ln()/4
        logm = [Decimal.from_float(float(mk[i])).ln() for i in hots]
        cold = np.ones(4096,dtype=bool)
        cold[hots] = False
        cold_cut = Decimal.from_float(float(mk[cold].min())).ln() - 160*root_two_log
        hot_margin = Decimal("Infinity")
        for h in range(4):
            assert Decimal(int(scores[h,cold].max()-piv[h]))/rms < cold_cut
            for j in range(161):
                picks = []
                for i,mu in zip(hots,logm):
                    x = Decimal(int(scores[h,i]-piv[h]))/rms - mu
                    cmp = x + j*root_two_log
                    native_cmp = x - Decimal.from_float(float(archive.GRID[j])).ln()
                    hot_margin = min(hot_margin,abs(cmp),abs(native_cmp))
                    assert (cmp>=0)==(native_cmp>=0)
                    if cmp>=0:
                        picks.append(int(i))
                        union.add(int(i))
                dense = np.flatnonzero(mk<=np.exp((scores[h]-piv[h])/np.sqrt(128))/archive.GRID[j])
                assert dense.tolist() == picks
    assert sorted(union) == hots.tolist()
    print("644 dense masks agree with high-precision native and ideal quarter-power cutoffs, smallest hot log margin",float(hot_margin))


def pivot_pairs():
    for w in [2,4,8,16,32]:
        base = np.tile(np.array([[1,-1,0,0],[-1,1,0,0]]),(w//2,1))
        q = np.array([1,1,0,0])
        assert max(1,(base@q).max()) == 1
        for a in range(0,w,2):
            alt = base.copy()
            alt[a:a+2,1] = alt[a:a+2,1][::-1]
            assert max(1,(alt@q).max()) == 2
            for e in range(1,w.bit_length()):
                b = 2**e
                lo = a//b*b
                x, y = base[lo:lo+b],alt[lo:lo+b]
                assert np.array_equal(np.sort(x,axis=0),np.sort(y,axis=0))
                ox = np.argsort(x,axis=0,kind="stable")
                oy = np.argsort(y,axis=0,kind="stable")
                assert np.count_nonzero(ox!=oy) == 2
                assert set(ox[ox!=oy]) == {a-lo,a-lo+1}
    print("31 alternatives preserve every dyadic pair/ancestor and alter two posting IDs per ancestor")


if __name__ == "__main__":
    exact_native_example()
    pivot_pairs()
