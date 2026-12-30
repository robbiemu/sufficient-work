# How many directions must actual Hadamard changes span?

The [sufficient condition for actual tables](gram.md#a-sufficient-condition-involving-actual-tables) would give a negative answer to [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) in scalar probes. Here is a necessary consequence of that condition. Unless the number of completions is very large, even changes on a vanishing fraction of the cells must span many dimensions through their Gram matrices. The argument extends [hitting at a fixed table](../hs-structure/certificates.md) by weighting cells according to a proposed subspace. The [rank of a change mask](../hs-structure/masks.md) concerns one change at a time.

## Statement

Take raw sign Hadamards $F$ of orders $d\to\infty$, $L=\Theta(\ln d)$, integer $r\ge1$ and fixed $c>0$. In [the two transforms](gram.md#the-two-transforms), $L=\ln(4D)$ and $r$ is the least power of two at least $16L$. Put
$$
 a=L^{-6},\qquad q=\left\lfloor c d^{25/24}/(\ln d)^{1/6}\right\rfloor,\qquad b=\lfloor q/4\rfloor .
$$
Let $\mathcal E_{\rm sign}$ contain precisely the integer words $v\in[-r,r]^d$ for which some set of at most $q$ entries of $F$ ensures $\|(F-B)v\|_1\le a d^{3/2}$ for every sign Hadamard $B$ agreeing there. **Assume** $\ln(1+|\mathcal E_{\rm sign}|)=o(d/L)$.

Start with any set of at most $b$ observations at $F$. Let $N$ count all labelled sign Hadamard completions, including $F$, and set $g=\ln(2N)$. For sufficiently large orders there are two cases. If $g\ge d^{97/96}$, the completions include $\exp(\Omega(d^{97/96}))$ inequivalent tables since signed permutations of both axes and optional transpose give at most $2^{2d+1}(d!)^2$ tables per class.

If $g<d^{97/96}$, one common set of at most $b$ further observations leaves only $B$ differing from $F$ in at most $8gd^2/q$ cells. For **every** column set $S$ of size $s\ge d/L$, write
$$
 D_B=(F-B)/2,\qquad P_B=D_B^\top D_B/d,\qquad C_B=(P_B[S,S])^\circ ,
$$
where the circle zeros the diagonal. The real span of the surviving $C_B$ has dimension greater than
$$
 m_*=\frac{a^4d^2q^2}{512^2s g^2}
      =\Omega\left(\frac ds\,\frac{d^{17/16}}{L^{73/3}}\right).
$$
When $g=\widetilde O(d)$ the bound is $\widetilde\Omega((d/s)d^{13/12})$.

More precisely, fix any linear map $\mathcal T$ on symmetric zero-diagonal $s\times s$ matrices with squared Hilbert–Schmidt norm at most $m_*$ in the Frobenius inner product. One can choose a sign word $x$ on $S$ and at most $b$ further observations so that **after any final set of at most $b$ observations** some surviving $B$ satisfies
$$
 \|(F-B)_{:,S}x\|_1>a d^{3/2},\qquad
 x^\top(C_B-\mathcal T C_B)x>a^2d/8 .
$$
Thus the residual has operator norm greater than $a^2d/(8s)$. If the surviving $C_B$ spanned at most $m_*$ dimensions, orthogonal projection onto their span would give zero residual and have squared Hilbert–Schmidt norm equal to its rank. This proves the dimension claim. The word may depend on the map.

## From a quadratic test to individual observations

Suppose $g<d^{97/96}$. Put $p=8g/q\le a^2/16$ for large $d$. Since $b\ge q/8$, $b$ independent uniform probes miss a particular change of area greater than $pd^2$ with probability at most $e^{-g}$. A union bound fixes the common set. Each survivor now has $\operatorname{tr}P_B\le pd$ because every changed cell contributes one to $\|D_B\|_F^2$.

For uniform independent signs $x$ on $S$, put $Z=\mathcal T^*(xx^\top-I_s)$. In the orthonormal symmetric basis with entries $1/\sqrt2$ in one off-diagonal pair, the coordinates of $xx^\top-I_s$ are $\sqrt2 x_jx_k$ for $j<k$. Their second moment matrix is $2I$ by independence. Hence
$$
 \mathbb E\|Z\|_F^2=2\|\mathcal T\|_{\rm HS}^2\le2m_* .
$$
At least half the words have $\|Z\|_F\le2\sqrt{m_*}$. Only $o(2^s)$ words padded by zeros off $S$ lie in $\mathcal E_{\rm sign}$. Fix a good word outside that set.

Write $F_S=F_{:,S}$ and give cell $(i,j)$ for $j\in S$ the signed weight $w_{ij}=F_{ij}(F_S Z)_{ij}/d$. Expanding $B^\top B=F^\top F=dI$ gives $D_B^\top D_B=(F^\top D_B+D_B^\top F)/2$. Since $D_B$ equals $F$ exactly on the changes and vanishes elsewhere, symmetry and the zero diagonal of $Z$ give
$$
 \sum_{j\in S,\,i:\,B_{ij}\ne F_{ij}}w_{ij}
 = \langle Z,F_S^\top(D_B)_{:,S}/d\rangle
 = \langle Z,C_B\rangle = x^\top(\mathcal T C_B)x .
$$
By Cauchy and $F_S^\top F_S=dI_s$, the sum of absolute weights is at most $\sqrt{ds}\|F_S Z\|_F/d\le2\sqrt{s m_*}$.

Sample in proportion to absolute weights. Each $B$ with $|x^\top(\mathcal T C_B)x|>a^2d/16$ is hit with probability at least $a^2d/(32\sqrt{s m_*})=16g/q$ per draw. If all weights vanish there are no such tables. Another union bound fixes at most $b$ probes eliminating them all since $Ne^{-2g}<1$.

Even after the final $b$ probes the total is at most $4b\le q$. The choice outside $\mathcal E_{\rm sign}$ gives a surviving $B$ with the claimed large response. By Cauchy,
$$
 x^\top P_B[S,S]x=\|(F-B)_{:,S}x\|_2^2/(4d)>a^2d/4 .
$$
Subtract the diagonal contribution at most $pd\le a^2d/16$ and the projected contribution of magnitude at most $a^2d/16$. This proves the residual bound.

## Example and scope

The diagonal control matters. For a skew signed permutation $J$, take $B=FJ$. Then $P_B=I/2$ and $C_B=0$ on every support. For example at order four take two copies of the block $\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$ on the diagonal of $J$. Every full sign word has energy $x^\top P_Bx=2$ despite zero off-diagonal contribution. These changes have area $d^2/2$, so the common observations exclude them at large orders in the second case.

This Python 3 check uses order-four Walsh, the last three columns and projection onto the adjacency matrix of a three-vertex path. It verifies the cell identity on all 768 completions and eight words, with 864 negative, 4416 zero and 864 positive projected scores.

~~~sh
python3 -B - <<'PY'
from fractions import Fraction
from itertools import product
F = [[(-1)**((i & j).bit_count()) for j in range(4)] for i in range(4)]
def dot(x, y):
    return sum(a*b for a, b in zip(x, y))
words = list(product((-1, 1), repeat=3))
def coefficient(x):
    return (x[0]*x[1]+x[1]*x[2])//2
assert sum(4*coefficient(x)**2 for x in words) == 2*len(words)
counts = [0, 0, 0]
for B in product(product((-1, 1), repeat=4), repeat=4):
    if any(dot(B[i], B[j]) for i in range(4) for j in range(i)):
        continue
    D = [[(f-b)//2 for f, b in zip(row[1:], other[1:])] for row, other in zip(F, B)]
    u, v, w = zip(*D)
    projected = Fraction(dot(u, v)+dot(v, w), 8)
    for x in words:
        z = coefficient(x)
        score = 4*z*projected
        total = 0
        for row, delta in zip(F, D):
            a, b, c = row[1:]
            total += Fraction(z*dot((b, a+c, b), delta), 4)
        assert total == score
        counts[1+(score > 0)-(score < 0)] += 1
assert counts == [864, 4416, 864]
print(counts)
PY
~~~

The observations can depend on the known center and use unlimited search. The check tests the identity only. Whether actual changes can sustain the required residuals after common observations remains open, as does unrestricted HS.
