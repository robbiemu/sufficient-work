# Testing actual rows can take square-root many trials when a blind sign works

This tests a way of avoiding public frequency coordinates after [a failed trial](jump.md). Given a physical row $f_i$, its own response is known by orthogonality. A product through $F$ gives the other response $FDf_i$. Try both $f_i$ and $Df_i$. On failure the **whole** response is available to choose the next row.

Use the [two-set test](../../docs/hs-pair.md#next-investigation), $n=16^k\ge256$, $r=\sqrt n$, disjoint $R,T$ of size $r$ and a prescribed balanced diagonal $D$. Write
$$
        G=[F_R;(FD)_T]/\sqrt n,\qquad E(z)=\|Gz\|^2,\qquad
        C=FDF^\top/n .
$$
The target is $E\le2(1+10^{-5})r$.

**Row trials.** A trial at any label $i$ reveals the raw row and the entire column $Ce_i$. All earlier replies and arbitrary computation can be used. There are no other hidden-table calls. The following task has deterministic worst-case cost $\Theta(r)$ trials. Return a passing sign word obtained by copying any one signed row on $D=+1$ and any possibly different signed row on $D=-1$. Neither the indices nor products need be returned. The lower bound still holds for words within $n/512$ sign changes of any such word.

For the upper bound on arbitrary $F$, try the $r$ labels of $T$. By symmetry of $C$ this gives the score $E(f_i)=n\sum_{j\in T} C_{ij}^2$ for every $i$ outside $R$. Those scores sum to at most $nr$ by orthogonality. Obtain one minimizing row with one more trial. Its score is at most $nr/(n-r)$, within the target. The upper bound uses at most $O(nr)$ other work.

## Hiding the row order

Use a public Walsh system in columns $x$ with bits numbered from zero. Only the permutation of physical rows is hidden. Use
$$
                  D(x)=(-1)^{x_0x_1+x_2}.
$$
This is balanced. Frequency blocks have eight labels each, fixing the bits above 2. Multiplication by $D$, or restriction to either sign of $D$, preserves each block's Walsh span. Call a block bad if its low indices $0,4$ are assigned to $R$, $1,5$ to $T$, and the other four to neither.

A splice from bad blocks has energy at least $n/4$. For rows in the same block the following exact eight-column calculation gives minimum sum of raw squared responses 16, across the 128 choices including the relative sign. Every raw sum scales by $n/8$ in its block. For rows from different blocks the two restricted pieces have disjoint spectral blocks. Each piece individually has at least one measured response of magnitude at least $2$ on eight sites, in **each** of the two panels. Indeed its low-bit spectrum is half the sum or difference of a single character spectrum and the $D$-modulated spectrum. The latter occupies all four frequencies with the opposite high bit of the low triple, with magnitude four by the two-bit bilinear sum. Each panel contains one of them. Multiplication of a restricted piece by $D$ only changes its overall sign. This also gives at least 16 in total before scaling.

~~~sh
python3 -B - <<'PY'
from collections import Counter
from itertools import product
f = [[(-1)**((i&x).bit_count()) for x in range(8)] for i in range(8)]
d = [(-1)**((x&3)==3)*f[4][x] for x in range(8)]
def score(z):
    return sum(sum(a*b for a,b in zip(f[i],z))**2 for i in (0,4)) + \
           sum(sum(a*b*c for a,b,c in zip(f[i],d,z))**2 for i in (1,5))
hist = Counter()
for i,j,s in product(range(8),range(8),[1,-1]):
    z = [f[i][x] if d[x]==1 else s*f[j][x] for x in range(8)]
    hist[score(z)] += 1
assert hist == {16:72,48:48,80:8}
print(sorted(hist.items()))
PY
~~~

By $\|G\|\le\sqrt2$, changing at most $n/512$ signs reduces the response norm by at most $\sqrt n/8$. Its remaining square is at least $9n/64>2(1+10^{-5})r$ for $r\ge16$.

Strengthen a trial to reveal the entire block with its eight physical assignments. Allow addressing by either physical row or Walsh label. This supplies $Ce_i$ exactly since no other block contributes. On every new request assign a fresh bad block, honoring the requested index. For a physical request take an unused frequency block and an appropriate one of the eight roles for the queried row. For a frequency request use its block. Fill all other roles from unused physical indices of the required kind. Up to $r/2$ blocks can be assigned since $n-2r\ge2r$.

If a solver stops after at most $r/2-2$ trials, the eligible set of words is independent of the permutation. For any eligible answer choose a witnessing splice and make both of its blocks bad if not already assigned. Complete the permutation arbitrarily. All replies still hold, but the answer fails. In particular a solver cannot bypass the bound by guessing a frequency that has never appeared.

## What one can do with no queries

On this very family simply use
$$
 z(x)=(-1)^{x_0x_2+x_1x_3+x_4x_5+x_6x_7+\cdots}.
$$
For $z,Dz$ alike, summing over $x_2,x_3$ fixes $x_0,x_1$ uniquely in every Fourier coefficient. Each later pair supplies magnitude two, so all raw magnitudes are $\sqrt n$. Thus $E(z)=2r$, and the same blind sign passes sharp HS on the two flat inputs. The entire construction works with any placement of the two halves by a public column permutation.

The lower bound needs both restrictions, on available queries and on candidate words. In particular one can learn a permuted Walsh row index at **every** site of the row axis by reading just the columns at single-bit inputs in $n\log_2 n$ scalar reads. The point is to change how candidates are constructed even if one is willing to read a complete response after every trial.
