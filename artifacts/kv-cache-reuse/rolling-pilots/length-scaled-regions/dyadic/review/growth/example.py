"""Check fixed-bank parameters, shape-independent residual slack and the sorted gather."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from hashlib import sha256
import json
import struct
import sys
import numpy as np
from bounds import coordinates, LineBuffer

def fixture(bank):
    data = bank.read_bytes()
    assert sha256(data).hexdigest() == "faffe6d44870f29ae52a3e50f2e0f6afd1d80d7b5ae8911a44e8b3e4b855588f"
    assert len(data) == 33024+12*2688
    basis = np.frombuffer(data, "<i2",count=128*128).reshape(128,128)
    scales = [struct.unpack_from("<656f", data,33024+2688*p) for p in range(12)]
    amax = max(max(abs(v) for v in s[:512]) for s in scales)
    gmin = min(min(s[512:640]) for s in scales)
    gmax = max(max(s[512:640]) for s in scales)
    pimax = max(max(s[640:]) for s in scales)
    assert amax < 2 and .12 < gmin <= gmax < .51 and pimax < 1.36
    assert min(min(s[640:]) for s in scales) >= 0
    col = max(abs(int(x)) for x in basis[:,0])
    assert F(col,4096)==F("0.20361328125") and F(col,4096*8) <= F(1,32)
    q = np.zeros((4,128))
    q[:,0]=[1,2,3,4]
    beta, E = coordinates(q,basis,.125)
    qbeta = np.rint(beta*2**20).astype("i8")
    assert np.array_equal(qbeta*2.**-20,beta)
    assert np.max(abs(qbeta)) < 2**20
    l1 = max(sum(abs(int(x)) for x in row) for row in qbeta)/2**20
    assert l1 < 5
    # Every product and partial sum in the fit is exact, even in a reordered reduction.
    # 128*2^20*2^15 < 2^53 in units of 2^-32.
    assert F(128*2**20*2**15,2**53) < 1
    r = isqrt(2**256//128)
    assert r*r*128 <= 2**256 < (r+1)**2*128
    upper=[]
    for h,row in enumerate(qbeta):
        err=0
        for j in range(128):
            terms = [int(c)*int(b) for c,b in zip(row,basis[:,j])]
            fit = F(sum(terms),2**32)
            mag = F(sum(map(abs,terms)),2**32)
            ideal = F((h+1)*r if j==0 else 0, 2**128)
            # Extra slack covers both fit endpoint roundings, y's enclosure and the subtraction.
            err += abs(ideal-fit) + mag/2**40 + F(1,2**48)
        upper.append(err*(1+F(1,2**36))/8)
        assert F(float(E[h])) <= upper[-1] < F(4,10**6)
    assert F(4,8)*F(r+1,2**128)<F(45,1000)
    assert F(5,32)+F(45,1000)+F(4,10**6)+F(1,1000)<F(21,100)
    assert F(8,10)*(1<<25)/(2*(1<<23)) > F(125,100)
    return dict(column=col/4096, max_beta_l1=l1, max_E=float(max(E)), max_E_bound=float(max(upper)),
                max_a=amax,min_g=gmin,max_g=gmax,max_pi=pimax)

class Tracked:
    def __init__(self,data):
        self.data=data
        self.dtype=data.dtype
        self.shape=data.shape
        self.seen=set()
    def __getitem__(self,index):
        assert not self.seen.intersection(index)
        assert len(set(index))==len(index)
        self.seen.update(index)
        return self.data[index]

def gathers():
    rng=np.random.default_rng(117)
    count=0
    for n in [1,4,65,192,8192]:
        x=np.arange(n*32,dtype="i8").reshape(n,32)
        src=Tracked(x)
        buf=LineBuffer()
        for size in [0,1,1,8,128,7,256]:
            ids=np.sort(rng.integers(n,size=size))
            assert np.array_equal(buf.take(src,ids),x[ids])
            assert sorted(src.seen)==buf.ids.tolist()
            count+=1
        assert np.array_equal(buf.take(src,np.arange(n)),x)
        assert len(src.seen)==n
        count+=1
    return count

if __name__=="__main__":
    assert __debug__
    print(json.dumps(dict(**fixture(Path(sys.argv[1])/"prefill-bank.bin"),gathers=gathers()),sort_keys=True,indent=2))
