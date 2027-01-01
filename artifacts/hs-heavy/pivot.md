# Hidden axes without a clean majority

The [projection test](moving.md) can use a Walsh table on a larger space even if some of its columns have **no physical representatives**. For a prediction that passes orthogonality, extend the discrepancy as a polynomial from the physical columns. We sample its extension using only actual columns. This makes the label problem different from guessing a hidden permutation first.

## Theorem

Take $n=2^m$ and arbitrary independent signed permutations of the two axes of a sign Hadamard of the form
$$
            (-1)^{a\cdot b+F(a)\cdot G(b)},\qquad
       a,b\in\mathbb F_2^m,\quad F,G:\mathbb F_2^m\to\mathbb F_2^r .
$$
Assume $2^r$ and $L$ bounded by powers of $m+1$, with upper bounds supplied, and that on **one** side, say the row side, the indicator of each fiber of $F$ has Walsh norm at most $L$ in the sense of [the indicator result](indicator.md). There is no hypothesis on $G$ beyond the displayed form and orthogonality of the actual table. Neither function nor either label system is given.

From scalar entries one can recover an exact linear circuit in deterministic $\widetilde O(n)$ charged work. Thus sharp [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for arbitrary banks and exact evaluation on all the bank vectors cost $\widetilde O(m_0n)$ for $m_0\ge1$ inputs, in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement). In particular this drops the quarter-density condition for $O(\log(m+1))$ disjoint affine pieces of any sizes with arbitrary common multipliers, by taking one bit per piece. A common multiplier across all other rows can be absorbed into the hidden column signs. More pieces are possible if their multiplier bits have small rank and the associated row fibers satisfy the norm bound.

## What a pivot makes visible

Use [binary Schur pivots](../hs-cube/pivot.md#why-the-same-list-works-at-later-pivots). Read an anchor row and column and dephase. Write each sign as $(-1)^{\text{bit}}$. The unknown bits are now $X_i^\top Y_j$ for
$$
       X_i=(a_i+a_0,F(a_i)+F(a_0)),\qquad
       Y_j=(b_j+b_0,G(b_j)+G(b_0)).
$$
Maintain an invertible bit minor of order $z$, initially zero. In the proof let $R,S$ contain its row and column vectors as rows, respectively, so its known matrix is $D=RS^\top$. With the selected entire lines read, the visible labels are
$$
       t_i=SX_i,\qquad x_j=D^{-1}RY_j .
$$
Predict $B_{ij}=\chi_{t_i}(x_j)$. A discrepant entry extends the invertible minor, since the scalar Schur complement over the binary field is then one. Each stage costs only $\widetilde O(n)$ for these operations. Repeated labels on either axis give identical predicted lines. Read both actual lines, which must differ, to get a discrepancy. This always applies when $z<m$.

For distinct labels work on $E=\mathbb F_2^z$, of size $N$ between $n$ and $2^r n$. Write $I$ for the visible row labels, $J$ for the column labels. Test orthogonality of $B$ by looking for a nonzero difference of two labels in $I$ with nonzero Walsh coefficient of $1_J$. Exact convolution and one scan to find witnesses cost $\widetilde O(n)$. If found, one of the two offending rows must disagree with the actual table. Henceforth assume the prediction is Hadamard.

The unknown residual bit is
$$
          X_i^\top(I_{m+r}-S^\top D^{-1}R)Y_j=\ell(X_i)\cdot k(Y_j)
$$
for linear maps to $m+r-z\le r$ bits, by the rank of this projection. Partition the rows in the proof by $(F(a_i),\ell(X_i))$. There are at most $p=4^r$ classes, the actual table has one common multiplier relative to the prediction on each, and a class maps to distinct $t_i$ by an affine map on its $a_i$. Each class has indicator norm at most $L$ before this map, by imposing affine equations within one fiber.

We need a norm bound for its image. Let the affine map have linear part $M$. Sum the indicator over fibers of $M$ to get the image indicator, since no two members collide. The unnormalized Walsh coefficients on $E$ are the unnormalized source coefficients at $M^\top \xi$ up to signs. Thus its normalized Walsh norm is at most $2^{m-\operatorname{rank} M} L$. Here $\operatorname{rank} M\ge z-r\ge m-r$ because $S$ has rank $z$ and only $r$ coordinates are dropped. Hence the uniform bound $L_1=2^r L$ suffices, and $\|1_I\|_{\mathcal A}\le L_0=pL_1$ by summing disjoint indicators.

## Extending from the physical columns

Suppose $s>0$ rows are wrong. Take a largest wrong class $C$ in label coordinates, $c=|C|\ge s/p$, with common multiplier $1-2f$ on $J$. Apply the [dense-piece lemma](indicator.md#obtaining-a-dense-piece-for-analysis) with $L_1$ on $E$. Put
$$
    Y=t_0+U,\quad u=|U|\le c,\quad Z=C\cap Y,\quad
    d=|Z|\ge c/H,\quad P=pH,\quad B_0=2^r P L_1 .
$$
In particular $u\ge d\ge s/P$ and $\|1_Z\|_{\mathcal A}\le L_1$. For $x_0\in J$ with $f(x_0)=1$ form
$$
         g(x)=d^{-1}\sum_{t\in Z}\chi_{t+t_0}(x+x_0)
            \quad(x\in E),\qquad
         v(x)=\chi_{t_0}(x)g(x)f(x)\quad(x\in J).
$$
As before $g$ is constant on cosets of $U^\perp$ and $\sum_{x\in E}|g(x)|\le NL_1/d\le NB_0/u$. Its mean square on $E$ is $1/d$. Its mean square on $J$ is **also** $1/d$ since $\chi_{t_0}g$ is a combination of distinct predicted rows, orthogonal in either normalized inner product.

On $J$ the vector $v$ belongs to the span of predicted rows at the $s$ wrong labels, by writing it as a combination of half differences and using the unchanged rows. Write $v=\sum a_t\chi_t$ there, summing over these labels. Define $\widetilde v=\sum a_t\chi_t$ on **all** of $E$. Evaluation at $x_0$ and the mean square estimate give
$$
       1\le\sum |a_t|\le \sqrt{s\,\mathbb E_J v^2}\le\sqrt P.
$$

All normalized inner products of combinations of the predicted rows agree on $J$ and on $E$. Thus
$$
        \mathbb E_E g\chi_{t_0}\widetilde v
           =\mathbb E_J g\chi_{t_0} v
           =\mathbb E_J v^2\ge 1/s .
$$
Some coset average of $\chi_{t_0}\widetilde v$ has magnitude at least $d/(sL_1)\ge1/B_0$. This function has Walsh norm at most $\sqrt P$. Use [the base-point and row choices](indicator.md#how-to-hit-the-right-row-and-column) with $N$ ambient sites, $L_1$ for row sampling and bias at most $1/(4B_0^2)$ for base points. As there, some choice designates a row of $Z$ and a base point $x$ with $|\widetilde v(x)|\ge3/(4B_0)$. Skip nonexistent row labels. There is **no need** for $x$ itself to be in $J$.

For $\lambda=\widehat{1_I}$ on $E$, computing the coefficients on $J$ gives
$$
     \widetilde v(x)=\frac Nn\sum_{q:x+q\in J}\lambda(q)v(x+q).      \tag{1}
$$
Truncate to $|\lambda(q)|\ge u/(8\cdot 2^r B_0^2 N)$. The pointwise cost is at most $1/(8B_0)$ by $\|v\|_1\le NB_0/u$ and $N/n\le 2^r$. At most $8\cdot2^r B_0^2 L_0 N/u$ shifts remain.

At each list of $u$ base points use [one common sample](moving.md#simultaneous-sampling-at-many-base-points) from the retained shifts, with integer weights $N|\lambda(q)|$ and
$$
      d_{xq}=\operatorname{sgn}(\lambda(q))1_J(x+q),\qquad
      \epsilon=(8\cdot2^r L_0 B_0^2)^{-1}.
$$
Allowing zero in $d_{xq}$ is immediate in that proof. The increment is still bounded by two and the corresponding terms of the signed lists are omitted. Thus the error in (1) for the sum of the terms kept, after sampling and scaling, is at most $(N/n)L_0\epsilon\sum |a_t|\le1/(8B_0)$, by using the known character expansion on $J$ in the analysis. An empty shift list cannot occur for a required hit.

Probe only when $x+q\in J$, on each designated row. Missing all discrepancies would give $f(x+q)=0$ on these sites from the row in $Z$. The estimated extension would vanish even at the large base point. This is impossible by the two error bounds.

Each parameter choice costs $\widetilde O(N)$, since there are at most $N/u$ designated rows for a given right hand side and the sampler charges the product of $u$ and the number of retained shifts, up to polylogarithms. All parameters other than $N,n,u$ and their scale ratios in these costs are polylogarithmic or bounded by a fixed power of polylogarithms. The sets $C$, $Z$ and $U$ are never found. If the side with the norm bound is unspecified, try the two orientations before declaring agreement. In each, first compute $\|1_I\|_{\mathcal A}$ by the public Walsh transform and skip that orientation if the value exceeds $L_0$. The promised orientation is never skipped, and this caps the costs of truncation and sampling on the other one too.

The search stops after at most $m+r$ successful pivots. The final circuit is a Walsh transform at order $N\le 2^rn$ with physical inputs placed at $J$, followed by output selection at $I$ and restoration of the anchor signs. This accounts for all setup and transforms.

## Why the extension matters

At order 16 take $I=\{(a,a_1a_2)\}$ and $J=\{(b,b_3b_4)\}$ on five bits. The restricted Walsh prediction is Hadamard, by summing over $b_1,b_2$ first. Both label sets span. Swap the two predicted rows with $a=0,e_1$. They share the relative multiplier $(-1)^{b_1}$. For their two-point class as $Z=Y$, let $t_0=0$, $x_0=(e_1,0)$. Then $g=1_{\{x_1=1\}}$ and $v=g|_J$. The extension is $g$ on the entire five-bit cube, since both frequencies belong to $I$. At $(e_1,1)$ the extension is one although this label is absent from $J$. Equation (1) recovers it using physical columns only. This illustrates the extension identity, without requiring the swap to be the residual of a pivot history.

The theorem is complementary to [the coset approximation criterion](../hs-cube/pivot.md#paying-for-hidden-binary-labels-at-every-pivot). It charges a restriction on indicators on only one side but does not cover arbitrary small binary excess rank. Even one nonlinear bit with large Fourier norm can violate the stated hypothesis. For larger $r$ the ambient transform and the enumeration of residual types may be too expensive.
