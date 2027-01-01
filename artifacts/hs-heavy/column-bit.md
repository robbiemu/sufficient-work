# One observed bit and one column bit

This finite control tests a first move outside the [observed row functions](subspace.md). Use order 256 Walsh in binary order. For an unused row $f_i$ score both $s=f_i$ and $s=Df_i$. Use $E(s)=(\|F_Rs\|^2+\|F_TDs\|^2)/256$. For the first trial enumerate all $h\in T$ with nonzero response in $FDf_i$. For the second use such $h\in R$. For each $h$ set $(-1)^b=f_if_h$ pointwise. Try the sign $s(-1)^{bc}$ for each of the eight physical address bits $c$. Count choices of $(h,c)$ including repeated words.

The [bilinear control](../../docs/hs-heavy.md#testing-an-actual-row-and-its-modulation) uses initial label 0. The [subspace control](subspace.md) uses the first eight blocks and initial label 2. In each case both initial trials fail at $32.00032$. There is a passing move for each branch. This uses the physical order and includes all nonzero labels. It gives no rule for cheaply picking $h$ on larger instances. The search deliberately includes column bits outside the observed rows.

~~~sh
python3 -B - <<'PY'
from collections import Counter
def row(i):
    return tuple((-1)**((i&j).bit_count()) for j in range(256))
def phi(a):
    return (-1)**((a&3&(a>>2)).bit_count())
W=[row(i) for i in range(256)]
D=tuple(phi(j&15)*W[128][j] for j in range(256))
R=[128+a for a in range(16) if phi(a)<0]+list(range(144,154))
T=[128+a for a in range(16) if phi(a)>0]+list(range(160,166))
def mul(x,y):
    return tuple(a*b for a,b in zip(x,y))
def inner(x,y):
    return sum(a*b for a,b in zip(x,y))
def score(z):
    return sum(inner(z,W[j])**2 for j in R)+sum(inner(mul(z,D),W[j])**2 for j in T)
def gate(f,g):
    return tuple(-1 if a==b==-1 else 1 for a,b in zip(f,g))
assert score(W[0])==160*256 and score(D)==96*256
def scan(start):
    for s,H in [(W[start],T),(mul(W[start],D),R)]:
        labels=[h for h in H if inner(mul(D,W[start]),W[h])]
        costs=Counter()
        for h in labels:
            b=mul(W[h],W[start])
            for j in range(8):
                z=mul(s,gate(b,W[1<<j]))
                e=score(z)
                assert e%256==0
                costs[e//256]+=1
        print(score(s)//256, len(labels), sum(costs.values()), min(costs), sum(k for j,k in costs.items() if j<=32))
scan(0)
R=[8*b+i for b in range(8) for i in (0,4)]
T=[8*b+i for b in range(8) for i in (1,5)]
D=tuple((-1)**((j&3)==3)*W[4][j] for j in range(256))
scan(2)
PY
~~~

The columns give starting energy, number of nonzero labels, moves tested, best energy and moves meeting the target.

```
160 10 80 0 1
96 6 48 24 19
64 1 8 32 2
64 1 8 32 2
```

Both starting responses are available from one modulated product and orthogonality after reading the starting row. Each additional label can cost a row and every move can cost two forward products. The replay evaluates the scores directly. A pass on these two tables is only a test of the move.
