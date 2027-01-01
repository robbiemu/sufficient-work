# How many rectangles must a transcript use?

Consider the two flat inputs in §§1 and 3 of the [supplied *HS-four-directions*](../../records/80ffd7ef-43bd-4a1c-8122-18d78e207c60.md). A deterministic selector can choose every scalar read adaptively, with free computation. We test the **shape of its final set of reads** on one table. Even a few rectangles chosen after seeing all the answers can cost a power more than linear. On the witness family the optimal tradeoff is sharp, and dispersed scalar reads suffice in linear number.

## Two tasks and the cost

Write $t=2^n$ and $W_t[y,x]=(-1)^{y\cdot x}$ in binary coordinates. A rectangle consists of any set of rows times any set of columns. Count every scalar sign read, including setup.

* **Pair.** Use the [aligned layout](profile.md) of order $d=Bt$ with dyadic $B$ and public blocks, $M[(a,y),(b,x)]=W_B[a,b]A_b[y,x]$. The $A_b$ are independent unknown raw sign Hadamards. The inputs are $\mathbf1/\sqrt d$ and $(\mathbf1-2\,1_S)/\sqrt d$. In every block $S$ has $g$ or $t-g$ sites, with $2\le g\le t/2$. We can prescribe all positions and use each size on half the blocks, giving Gram matrix $I_2$. Require just one shared [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). Put $T=\sqrt{2d\ln(8d)}$, assume $B\ge8T$, and take $h=\lfloor\log_2 g\rfloor$. Within each block project reads to $(y,x)$, ignoring the outer row $a$ and repetitions.
* **Sums.** On one unknown raw sign Hadamard of order $t\ge2$, return its entire vector of ordinary row sums exactly. Take $h=n$ and use the actual observed addresses.

Suppose in each block the observed set is the union of at most $k\ge1$ rectangles and at most $t/8$ further cells. The rectangles are fully measured, may overlap arbitrarily and need only describe the transcript on the specified center. Define
$$
 F(h,k)=
 \begin{cases}
 k\,2^{h/k} & k\le h,\\
 \max\{1,h/\log_2(1+k/h)\} & k>h .
 \end{cases}
$$
The pair costs $\Omega(d F(h,k))$ reads and sums cost $\Omega(t F(h,k))$. In both cases a public subfamily already forces these bounds and admits matching upper bounds with $k$ rectangles and **no** further cells. Thus for a polynomial minority $g$ and $d$ polynomial in $t$, any fixed $k$ costs a polynomial factor. Near-linear reads need $\Omega(\log t/\log\log t)$ rectangles. There is no restriction on the number of adaptive rounds.

## Forcing many hits at every scale

Use the [binary Walsh network](../h-geometry/flags.md) with one unknown cut per block and public bit order. For some $1\le p\le h$, put $r=2^p$, write $y=(u,v)$ and $x=(i,j)$ with $u,i$ the first $p$ bits, and take
$$
 A[y,x]=c_x W_t[y,x]\,\eta(v,i).
$$
The $c_x$ are public signs. Each of the $t$ tiles indexed by $(v,i)$ has its own arbitrary sign $\eta(v,i)$. Distinct $v$ give orthogonal rows by summation over $j$, and at equal $v$ distinct $u$ give orthogonality by summation over $i$. The center has every tile sign positive, so every cut is available at the same transcript. This uses the [independent ranges](../h-geometry/ranges.md) and [odd coset counts](../kh-sprint-2026-12-19/h1/moore.md) in a single fixed pair.

For the pair use $c_x=1$. In each block choose a public column order putting odd numbers of minority sites in at least $r/2$ prefixes $i$ **simultaneously** at every cut. This only permutes the witness tables within the given blocks. Start a binary prefix tree with parity $g\bmod 2$. Give an even node two odd children and an odd node one odd and one even child. The odd count obeys $m_{2r}=2r-m_r$, hence $m_r\ge r/2$ for $r\ge2$. At depth $h$ put one site at each odd leaf and fill to $g$ in pairs. Leaf capacity $t/2^h$ is even and $m_{2^h}\le g\le t-m_{2^h}$, so this fits. Complementation preserves all these parities.

Fix $p,v$. At outer row zero and $u=0$, half the difference of the two responses, in raw units, must lie in $[-T,T]$. Every missed tile at this $v$ with odd $S$ count contributes an independent choice of sign times an odd integer, whatever mask was returned. Flipping any subset preserves every observed cell, hence the entire run. The sum of the range widths gives at most $T$ such misses across blocks. Summing over $v$ gives at most $(t/r)T$ misses at cut $p$. Each block has at least $t/2$ odd tiles there. At most $4T/r$ blocks hit fewer than $t/4$ tiles. Since $\sum_{p\ge1}2^{-p}=1$, **all but at most $4T$ blocks hit at least $t/4$ tiles at every cut**.

For sums take $c_x=(-1)^{x_nx_{n-1}+x_{n-2}x_{n-3}+\cdots}$ with disjoint adjacent pairs from the end. At row $(0,v)$ the tile contribution before $\eta$ is $\sum_j c_{(i,j)}(-1)^{v\cdot j}$. Each complete pair in the suffix gives a factor of magnitude two. At most one unpaired suffix bit remains, with a linear phase after fixing $i$. Its factor is nonzero for half the frequencies on that bit. Thus at least $t/2$ tiles must be hit at every cut, since flipping any one missed nonzero term changes an actual row sum.

## The area bound

Consider one block hitting $t/4$ tiles at every cut. Discarding up to $t/8$ cells leaves $t/8$ hits. Let $Q$ be the union size of the covering rectangles, with heights $a_i$ and widths $b_i$. Assign each cell of their union to one rectangle containing it and write $tz_i$ for the number assigned to rectangle $i$. At scale $p$ its assigned cells hit at most $t f_i(p)$ tiles, where
$$
 f_i(p)=\min\{1,z_i,a_i2^p/t,b_i2^{-p}\}.
$$
Indeed a row touches at most $2^p$ tiles and a column at most $t/2^p$. Thus $\sum_i f_i(p)\ge1/8$ at integer cuts. It is at least $1/16$ throughout $[0,h]$ by moving at most one unit to an integer cut.

Take the union of intervals $[\log_2(t/a_i),\log_2 b_i]$ of total length $D$, ignoring empty intervals and empty rectangles. Outside this union one geometric term of each $f_i$ is below one. Each of its two tails integrates to at most
$$
 H(z_i)=\int_0^\infty \min(z_i,2^{-x})\,dx .
$$
Consequently $h\le D+32\sum_i H(z_i)$.

To control $D$, discard rectangles dominated in both dimensions by another, retaining one of each tied size. Their intervals were contained in retained ones. Order the rest by increasing $b_i$, hence decreasing $a_i$. Put $b_0=0$ and let $\ell_i$ be the new length added by interval $i$. Then
$$
 t(2^{\ell_i}-1)\le a_i(b_i-b_{i-1}),\qquad
 \sum_i a_i(b_i-b_{i-1})\le Q.
$$
The first follows by taking the new left endpoint to be $\log_2\max(t/a_i,b_{i-1})$. For the second, at least $a_i$ rows of the union have degree at least $b_i$. Sum the counts of rows above each degree threshold. This pays for overlaps only once.

Pad the lengths and the original assignments separately to $k$ with zeros. With $x=Q/(kt)$, concavity of $\log$ and $H$ gives
$$
 h/k\le \log_2(1+x)+32H(x).
$$
For $h/k\ge1$ this forces $x$ bounded away from zero, then $x\gtrsim2^{h/k}$ since $H\le\log_2 e$. For $0<x\le1$, $H(x)=x\log_2(e/x)$. Thus for $u=h/k<1$ we get $x\gtrsim u/\log_2(1+1/u)$, by substituting a sufficiently small constant times this last ratio in the increasing right side. Also $Q\ge t/8$. This proves the claims by summing over good blocks. If the rectangles merely cover the reads, the same proof bounds their union area, which may exceed actual cost.

**Whole lines.** At every tested $r$ a good block covered by $L_R$ rows, $L_C$ columns and $q$ other cells satisfies
$$
 q+rL_R+(t/r)L_C\ge t/4.
$$
Taking $r$ within a factor two of $\min(2^h,\sqrt t)$, using only full lines costs $\Omega(t\min(2^h,\sqrt t))$ per good block, as the union costs at least $t(L_R+L_C)/2$ for distinct lines. On the pair this matches [reading the minority columns and copying a row](profile.md) even for arbitrary private tables when $4g^2\ln(4d)\le t\ln 2$.

One can also give away those lines and $t/16$ scattered cells before counting rectangles. Restrict to consecutive cuts satisfying $rL_R+(t/r)L_C\le t/16$. Each still needs $t/8$ hits from the rectangles. The area proof applies with $h$ replaced by the number of retained cuts whenever positive, translating the integration interval accordingly.

## Matching schedules on the witness family

Use outer row $a=0$ for the pair. Remove the known $c_x W_t[y,x]$ from each reply. We show that the selected cells determine the whole table, allowing each block its own unknown cut. For $k\le h$, partition the $h$ cuts into $k$ consecutive bands of lengths at most $\lceil h/k\rceil$. For a band $[a,b]$ read
$$
 y_{\le a}=0,\qquad x_{>b}=0.
$$
This rectangle costs $t2^{b-a}\le t2^{h/k}$. In particular it includes the rectangle for every single cut $p$ in the band, $y_{\le p}=x_{>p}=0$. To see that these single-cut rectangles suffice, compare proposed cuts $p\le p'$ at fixed shared variables $x_{\le p},y_{>p'}$. One function depends further only on $y_{p+1:p'}$, the other only on $x_{p+1:p'}$. The rectangle at $p$ forces the first constant by setting those extra column bits to zero. The one at $p'$ forces the second constant with the same value. This also gives the matching whole-line schedule by taking all columns with $x_{>h}=0$, or all rows with $y_{\le\lfloor n/2\rfloor}=0$ together with all columns with $x_{>\lfloor n/2\rfloor}=0$.

For $h<k<6h$ use $h$ single-cut rectangles. At $k\ge6h$ partition the cuts into bands of length $L=\min(h,\lfloor\log_2(k/(3h))\rfloor)$, shortening the last as needed. In a band $[a,b]$ fix $y_{\le a}=x_{>b}=0$ as before. In the middle $a+1,\ldots,b$ read only pairs
$$
 (y_{\rm mid},x_{\rm mid})=(q,\pi(q)),\qquad
 \pi(q)\in\{q,Uq,U(q+\mathbf1)\},
$$
where $U$ is binary lower bidiagonal with ones on both diagonals. Each fixed pair gives one rectangle. This costs at most $3t$ cells per band and at most $3h\,2^L\le k$ rectangles in total, giving $O(tF(h,k))$ cells.

Again fix the shared variables of two proposed cuts $p\le p'$. In the band containing $p$, let $I$ be the portion of $p+1,\ldots,p'$ inside its middle. Later differing column bits are zero while later differing row bits are free. On $I$ the three rules induce
$$
 x_I=y_I,\qquad x_I=U_I y_I+c,\qquad x_I=U_I y_I+c+e_1
$$
when $I$ is nonempty. Indeed the preceding middle output bits are fixed, determining the preceding argument bits of $U$ identically in both transformed rules. On $I$ adding ones changes the output by $U_I\mathbf1=e_1$. Later middle bits impose no further constraint, since only their row bits can be prescribed.

The identity rule forces both functions here to agree as a function of the common argument on $I$, independently of the later free row bits. This function is invariant under $z\mapsto U_I z+c$ and translation by $e_1$. Conjugating gives translations by every $U_I^j e_1$, which span since $(U_I-I_{\rm id})^j e_1=e_{j+1}$ for $0\le j<|I|$. So the first function is constant. For empty $I$ the identity rule already gives this. Finally the identity rule in the band containing $p'$ realizes every assignment of the second function's variables, forcing the same constant everywhere.

Try all $h$ cuts, filling the tile signs from the observations and keeping any consistent cut. The identity samples alone touch every tile of each proposed cut. This costs only polylogarithmic overhead. Each recovered block acts by the public column order and signs, Walsh on $j$, tile signs, then Walsh on $i$. Including the outer Walsh gives a circuit of size $O(d\log(2d))$. The [charged circuit selector](../kh-sprint-2026-12-19/h1/circuit.md) gives the pair's sharp mask in $\widetilde O(d F(h,k))$ exact-real work including setup. Sums use direct application to ones. Taking the entire cut range as one band with all three rules uses at most $3t$ cells per block. Thus this obstruction leaves unrestricted scalar access open even though it sharpens the cost of concentrating those reads.

## Small check

At $t=4$ the identity rule by itself in band $[1,2]$ cannot distinguish tile signs $(-1)^{y_2}$ at cut one and $(-1)^{x_2}$ at cut two. With the paired column signs their row sums at $y=(0,1)$ are $-2$ and $2$. The following replay also checks all pairs of cuts at $t=32$ for five band lengths. Join the two tile labels observed at each address. Equality everywhere is forced exactly when the graph has one component per assignment of the shared bits.

~~~sh
python3 -B - <<'PY'
from itertools import combinations_with_replacement
def signs(y, x):
    c = (-1)**((y & x).bit_count() + (x == 3))
    return c*(-1)**(y & 1), c*(-1)**(x & 1)
assert all(len(set(signs(y, 2*i+y))) == 1 for y in range(2) for i in range(2))
print([sum(v) for v in zip(*(signs(1,x) for x in range(4)))])
n, t, checks = 5, 32, 0
def tile(p, y, x):
    return ((x >> (n-p)) << (n-p)) | (y % (1 << (n-p)))
for L in range(1,n+1):
    cells = []
    for a in range(1,n+1,L):
        b = min(n,a+L-1)
        for y in range(t >> a):
            q = y >> (n-b)
            u = q ^ (q >> 1)
            for z in {q, u, u ^ ((1 << (b-a)) >> 1)}:
                for i in range(1 << a):
                    cells.append((y, (i << (n-a)) | (z << (n-b))))
    for p,r in combinations_with_replacement(range(1,n+1),2):
        lab = list(range(2*t))
        for y,x in cells:
            i,j = lab[tile(p,y,x)], lab[t + tile(r,y,x)]
            lab = [i if v == j else v for v in lab]
        assert len(set(lab)) == t >> (r-p)
        checks += 1
print(checks)
PY
~~~

Expected output is `[-2, 2]` and `75`. The check concerns the small ambiguity and identification schedules. The asymptotic probe bounds use the proofs above.
