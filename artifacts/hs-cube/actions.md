# Learning what a column product does to every other column

The [intermediate-peak alternative](triples.md) can return a large peak with no useful residual after removing the large coefficients. Keep **all** the coefficients and consider multiplication by a fixed pair of physical columns as a linear operator. The operators commute. If they are sparse, even up to unknown low rank, we can use them to sign the full bank. No hidden group, model of the wiring, or generator labels are required.

One call gives a full product by the raw order-$n$ sign Hadamard $A$ or $A^\top$ on polynomially bounded integers. Count calls separately from the other [exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement). Large integer registers are used **between** calls. There are no other scalar reads. Paying for products on arbitrary raw tables remains open.

## A signing algorithm with an alternative outcome

Write $H=A/\sqrt n$ and $C_j=A[:,j]$. Fix an anchor column 0. For a column $j$ let
$$
 D_j=\operatorname{diag}(C_0\odot C_j),\qquad
 M_j=A^\top D_j A,\qquad T_j=M_j/n .
$$
The $M_j$ are integral and the $T_j$ are commuting symmetric involutions. Row $i$ of $M_j$, read as a column, is
$$
              z_{ji}=A^\top(C_0\odot C_j\odot C_i).                \tag{1}
$$

Fix known integers $s\ge1$, $r\ge0$, $b\ge0$ with $s,r,2^b$ at most polylogarithmic in $2n$. Set $h=(r+1)s$. For $1\le m\le n$, each of the following tasks has a deterministic algorithm with $\widetilde O(m)$ calls and $\widetilde O(mn)$ other work.

* Give a sharp [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on any $m$ real inputs.
* Give a [scored move](../hs-transcripts/motion.md#paying-for-a-list) at a specified state, for any nonempty live set $J$ of size $k$. The affine coefficients $U_i,V_i$ with $\||U_i|+|V_i|\|_2\le1$ and the nonnegative weights of total one are supplied. For tests $a_{ip\sigma}=U_i+\sigma V_i\odot A[p,:]$ and $G=\sum w_{ip\sigma}a_{ip\sigma}a_{ip\sigma}^\top$, require the two boxes of that request and
$$
        \|v\|^2\ge k/\mathrm{polylog}(2n),\qquad
        v^\top(G-\operatorname{diag}G)v\le (2\nu/k)\|v\|^2
$$
  for any specified inverse-polylogarithmic $\nu>0$. In the flat case with any output half we can instead get $\Omega(k/\log(2n))$ tight inputs and nonpositive score.

In place of a solution, the algorithm may return **$b+1$ distinct columns $j$ other than the anchor**. For each such $j$ it gives $r+1$ distinct indices $i$ and the full measured responses (1), with
$$
 \left|\operatorname{supp}\left(\sum_i u_i z_{ji}\right)\right|>h
             \qquad\text{for every nonzero real coefficient vector }u. \tag{2}
$$
The $i$ differ from 0 and $j$, since either repetition gives support one. Each indicated set of rows stays independent even after deleting **any** $h$ response coordinates.

A sufficient promise for success on either task is that for all but $b$ columns $j$,
$$
 M_j=B_j+E_j,\qquad \operatorname{rank}_{\mathbb R} B_j\le r,\qquad
              |\operatorname{supp} E_j[i,:]|\le s\quad\text{for every }i.     \tag{3}
$$
Indeed, among $r+1$ rows one can cancel their $B_j$ parts and the remaining support is at most $h$. No decomposition need be supplied. Only $O(\log n)$ permanent panel actions are used. Candidate reads including failed splits can number $O((r+1)\log n)$. A statement using row products in (1) gives the guarantee for the transpose. For the zero-score cube either orientation suffices. One additional product on the sign word before scaling implements the interchange of boxes. Forward HS here uses column triples.

## Estimating an action and learning from a wrong row

Once $C_0,C_j$ have been measured, $M_j x$ on a short integer vector takes two calls. Fix $j$ and abbreviate $M=M_j$. Maintain $l\le r$ true rows of $M$ in a matrix $W$, initially empty. In $\widetilde O(n)$ work and polylogarithmically many calls we build a rational matrix $\widehat M$ of rank at most $l$ plus a row-sparse correction. Its guarantee for each true row $y$ separately is
$$
        \min_\alpha |\operatorname{supp}(y-\alpha W)|\le h
            \quad\Longrightarrow\quad
            \text{the predicted row is exactly }y.                  \tag{4}
$$
Here $\alpha$ ranges over real row vectors.

**Finding the coefficients.** Remove $O((h+1)(l+1)^2)$ coordinate positions $E$ so the remaining columns of $W$ have rank zero or have $2h+1$ disjoint bases for their common span. Greedily find a basis, set it aside and repeat. Whenever the remaining rank drops before enough disjoint bases have been found, move the bases just found to $E$ and restart at the smaller rank. Each restart costs at most $(2h+1)l$ positions and there are at most $l$ restarts. Write $F=[n]\setminus E$.

Use unit products to obtain the columns of $M$ in $E$ and in the bases. For each $y$, interpolate on each basis separately to predict a vector in the row space of $W_{:,F}$. Compare these vectors by their values on the first basis and take a strict majority, using zero if none or at rank zero. Under (4) at most $h$ disjoint bases meet the errors, and every clean basis gives the same vector on $F$.

Keep these predictions factored. Fix independent rows spanning the row space of $W_{:,F}$. They give a nonsingular square minor on **every** basis since the restriction to any such basis is injective on this row space. Use the coefficients from one winning basis, with shared denominator the product of the absolute determinants of all these minors, or one at rank zero. Cramer's rule bounds the bit lengths by a polynomial in $\log(2n)$ even if some predictions are bad, since the entries of $M$ are bounded by $n$ and the number and order of the minors are polylogarithmic. Use the exact entries on $E$ separately.

The first basis alone need not give a denominator for the majority in this interpolation procedure. With $h=1$, one spanning row $(2,3,3)$ and data $(0,1,1)$ the winning coefficient is $1/3$. The first minor has determinant two. The product $2\cdot3\cdot3$ clears the winning coefficient. This is an interpolation example without a Hadamard assumption.

**Recovering the errors.** On $F$ measure sums of $y$ in every residue class of each of the first $1+\lceil h^2\log_2(2n)\rceil$ primes, both unweighted and weighted by each individual bit of the coordinate index. These are products by $M$ on zero-one inputs, shared across rows. Subtract the predictions using their factors. If the residual is supported on at most $h$ indices, some prime separates them, since a pair collides for at most $\log_2(2n)$ primes. Choose a prime maximizing the number of buckets with nonzero sum. Under the sparsity condition, *every* maximizing prime separates the support. In each nonzero bucket division of each bit sum by the plain sum gives the index bits. Retain the plain sum as the correction. Use no corrections on $F$ if the count exceeds $h$ or the bits fail to give valid indices in their buckets. In all cases store at most $h$ corrections per row on $F$, with the same denominator. This proves (4).

We can multiply $\widehat M$ or its transpose into any vector in $\widetilde O(n)$ arithmetic. If a later test exposes an incorrect row, read the full true row using symmetry and one $M$ product. Append it to $W$ and rebuild this action. Each appended row differs from **every** combination of its predecessors at more than $h$ coordinates. Taking the last nonzero coefficient in any combination proves (2) for all the appended rows. Once there are $r+1$, mark this $j$ exceptional and discard its prediction. The next sections show how to use up to $b$ such indices exactly and how to locate an incorrect row.

## Packing projections for a panel

A panel of $t=O(\log(2n))$ selected columns labels each physical row $p$ by the diagonal signs $D_j[p,p]$ in that panel. Use only occupied labels. Let $B$ be one cell, with signs $b_j(B)$, and put
$$
 g_B=A^\top(1_B\odot C_0), \qquad
 g_B(i)=\sum_{p\in B}D_i[p,p].
$$
In particular $g_B$ costs one call if requested separately. The formula
$$
       g_B=n\prod_{j\ {\rm in\ panel}}\frac{I+b_j(B)T_j}{2}\ e_0       \tag{5}
$$
follows by conjugating the diagonal projections through $H$.

First partition by the exceptional members of the panel. Compute $g_L$ exactly for each nonempty cell $L$ of **that** partition by at most $2^b$ calls, including the single cell if there are no exceptions. This implements the exceptional factors of (5). Apply the other factors in panel order to $g_{L(B)}$, for the unique $L(B)$ containing $B$, now using $\widehat M_j/n$ in place of $T_j$. Write the resulting prediction as $x_B/a$ with a common positive integer denominator. With $\widehat M_j=N_j/d_j$ as above, each step applies
$$
             nd_j I+b_j(B) N_j
           \quad\text{and multiplies the denominator by }2nd_j .
$$
We need no commutation of the predictions. Their numerators, including intermediate ones, and $a$ have polylogarithmic bit length per entry by the matrix row-sum bound per step. For instance if all integer factors have maximum absolute entry at most $D\ge2$, take $R=n(nD)^t$ as a uniform numerator bound. A suitable $D$ can be computed from separate factor bounds without expanding any matrix.

**One shared evaluation.** Pack the cells in the [one-axis Chinese remainder calculation](../kh-sprint-2026-12-19/h1/crt.md#encoding-one-axis). Use one prime power $q_B$ of polylogarithmic bit length for each cell and idempotents $E_B$ modulo $Q_*=\prod_B q_B$. The initial vector and one packed sign per ordinary panel member are
$$
   \sum_L\left(\sum_{B\subseteq L} E_B\right)g_L,\qquad
   \sum_B b_j(B) E_B .
$$
Use the same factored integer matrices $N_j$, multiplying their outputs by the respective packed signs. The result $X_i$ reduces to $x_B(i)$ modulo $q_B$ for each $B$. We only decode after forming one of
$$
    \sum_{i\in I} X_i^2,\qquad
    \sum_i (X_i^2-a^2)^2 .                                         \tag{6}
$$
Take $q_B>2n(1+R^2+a^2)^2$ for these uses. Even if all the predictions are wrong the answers per cell are exact. We can form other integer polynomials below with appropriately increased prime powers.

No modular reduction of the individual $X_i$ is needed. Each step increases the bit length by at most $\log_2 Q_*+\mathrm{polylog}(2n)$ from the packed sign, short integer factors and sums of at most $n$ terms, up to a constant factor in this increment. Thus register lengths stay $\widetilde O(n)$ even through polylogarithmic polynomial degrees. The initial setup, all factored multiplications, a single root reduction and the remainder tree together cost $\widetilde O(n)$ for (6). This counts arithmetic and uses no unit-cost floor or indexing by packed integers. The oracle never sees a packed input.

**Tracing an error.** Whenever a test proves $x_B\ne a g_B$ for one specified cell, replay its individual calculation without packing. Start from the exact $g_{L(B)}$. At each ordinary factor compare the predicted numerator operation with the one using $d_j M_j$ in place of $N_j$ on that same vector. Each comparison costs polylogarithmically many calls. Indeed the vector has polylogarithmic bit length per entry and one may apply $M_j$ to each signed bit plane and recombine. Some comparison differs by (5). A differing output index gives a wrong row of $\widehat M_j$, which we repair or charge as above.

## Discovering a separating panel

Initially the panel is empty. The number $P$ of ordered distinct pairs still in a common cell equals $\sum_B |B|(|B|-1)$. For a candidate $i$ the number remaining after appending it is
$$
 f(i)=\sum_B \left(\frac{|B|^2+g_B(i)^2}{2}-|B|\right).
$$
For the true vectors, $\sum_i g_B(i)^2=n|B|$ by orthogonality. So the average of $f(i)$ is $P/2$. This is the same halving principle as in [learning the repeated factors](../hs-structure/frames.md#a-short-panel-which-tolerates-hidden-shifts).

While $P>0$, use (6) to check $\sum_i x_B(i)^2=a^2 n|B|$ separately for each cell. A violation identifies a cell to trace. Otherwise replacing $g_B$ by $x_B/a$ gives a predicted $f$ with the correct average. Bisect the candidate index set, keeping a half with no larger predicted average. To score a half use just the first expression of (6), then sum over cells. This takes $O(\log(2n))$ such calls to the internal calculation. At one remaining candidate $i$ read $C_i$ and compare all its true cell sums with the predicted ones, using the singleton version of (6) to compare squares. Any disagreement of squares identifies a cell to trace.

If the squares agree, the true pair count at least halves. Append $i$ and prepare its predicted action. It cannot be column 0 or a previous panel column, since these separate no remaining pairs. Successful splits are permanent, including after a repair. Thus the panel reaches singleton cells after $O(\log(2n))$ successful splits. Each trace increases one list of learned rows, hence there are at most $(r+1)$ times the panel size many traces. Terminate with (2) on the $(b+1)$st exceptional member. This accounting includes repairs during the final task.

## Spending the predictions

Once each cell is a singleton $\{p\}$, check the second expression of (6) at every cell. A nonzero sum proves an error at $p$. Otherwise
$$
                   \widetilde A[p,i]=C_0(p)x_{\{p\}}(i)/a
$$
defines a sign matrix. Orthogonality of the prediction is unnecessary. For any of the scan's [common subset queries](../kh-sprint-2026-12-19/h1/scan.md#1-common-subset-queries) generate the column codes as above, this time packing across $p$ and multiplying the initial coefficient of each idempotent by $C_0(p)a^{-1}\bmod q_{\{p\}}$. Omit the primes dividing $a$ in the sieve, at most $\log_2 a$ of them. Extended Euclid on short inputs suffices. The prepared codes now have residues $\widetilde A[p,i]$. Use the moduli for the original integer query. The [factor-code substitution](../kh-sprint-2026-12-19/h1/factor-codes.md#substituting-row-bits-in-a-residue-calculation) applies with the same bit-length accounting as (6), including throughout each list polynomial. A separate bank slice pays $\widetilde O(n)$, so the total per query is $\widetilde O(mn)$.

**Sharp mask.** Run the [scan](../kh-sprint-2026-12-19/h1/scan.md) on $\widetilde A$. Use its [integer final check](../kh-sprint-2026-12-19/h1/circuit.md#checking-the-result) with the original real bank, once through the codes and once through actual bounded products. If the rounded signed products agree, the guarantee transfers with the stated allowance for rounding. Otherwise a differing physical output $p$ proves an error at $\{p\}$. Trace it and retry with the updated predictions.

**Affine score.** Restrict the coefficients to $J$. Round $U_i,V_i$ toward zero on a common grid with denominator $n^{12}$. The rounded test rows still have norm at most one. Apply the [capped merge construction](../kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree) to them with the stated weights and the predicted sign table. It gives signs $z$ on $J$ with every rounded projection bounded by $K=O(\log^5(2mn))$ and weighted squared projections at most the weighted sum of squared row norms. Use a known upper bound $K\ge1$ from that construction. Test the rounded projections and the row norms by the actual products. The only sign-dependent terms are the products against the rounded $V_i\odot z$ and the pointwise product of the rounded $U_i,V_i$, with denominators cleared. A difference again identifies a row. In case of agreement a test changes by at most $2n^{-11}$ on restoring the original coefficients, and the change in the excess of its squared projection over its squared norm is $O(n^{-10})$. For large $n$ the total weighted excess is at most $2\nu$. Taking $v=z/(K+1)$ on $J$ gives both required boxes and the claimed score. For bounded orders use a scan with unit queries or a single unit direction for the motion task.

**Flat supports.** Use any
$$
  \ell=\left\lfloor k/(2\ln(4n(1+2n^3)))\right\rfloor
$$
positions in $J$ and the indicator of these positions in the [discounted construction](../hs-structure/discount.md#from-the-comparison-to-faces), with weights the indicator of the specified output half $R$ and tolerance one. It uses the same subset interface. Compare the raw signed indicator products against actual products as above. In case of agreement, $\|Av\|_\infty^2\le2\ell\ln(4n(1+2n^3))\le k$ and $\|P_R Av\|^2\le n\ell/2$ by integrality. Thus $\sqrt{n/k}\|Hv\|_\infty\le1$ and $v^\top H^\top(2P_R-I)Hv\le0$. If $\ell=0$ take one live unit vector, for which the score is zero. This gives the claimed number of tight coordinates for every $k$.

## Example and limits

At order four take binary Walsh with column labels $0,1,2,3$. The anchor is constant and $M_j=4P_j$ with $P_j$ the permutation by XOR with $j$. With $r=b=0$, $s=1$, the initial pair count is 12. Column 1 leaves four pairs. For the cell of rows 0 and 2 the vector $g_B$ is $(2,2,0,0)$. The squared sums equal eight on that cell as required. Column 2 leaves no pairs and (5) applied to the label $(-1,+1)$ gives $(1,-1,1,-1)$, row 1. A deliberately wrong prediction $M_1=0$ would give $(2,0,0,0)$ at each cell just after the first split, failing the squared sum immediately. The actual one-sparse interpolation cannot make this error.

Consider a [two-group example](../kh-sprint-2026-12-19/h1/two-groups.md)
$$
       A[(a,u),(b,v)]=(-1)^{u\cdot b+f(a)g(b)+v\cdot a}
$$
with each index field of even binary length $t$, so $n=2^{2t}$. Take the all-zero column label for the anchor and $f(0)=g(0)=0$. The sum over $u$ forces $b_* = b_i+b_j$ in (1). The remaining response is a translated Walsh spectrum in $a$ of
$$
           (-1)^{f(a)(g(b_i)+g(b_j)+g(b_*))}.
$$
If $f$ depends on only $e=O(\log\log n)$ bits, all these supports have size at most $2^e$. Yet the row version can have peaks $n^{3/4}$ if $f(a)=a_1a_2$ and $g$ is a sum of disjoint products of pairs of bits covering all $t$ positions. Take the row fields $0,e_1,e_2$ and use the two-bit Walsh coefficients of $(1,1,1,-1)$, all of magnitude two, in each factor. Thus the two orientations need not behave alike.

If $f=g$ is this full pairing, every nonzero $b_j$ has $2^{t-1}$ choices of $b_i$ making the exponent multiplier one by nondegeneracy of the polar form. These responses have disjoint supports of size $2^t$, so (2) really can hold for polylogarithmic parameters even in both orientations. The two-group algorithm already handles this family by other means in the raw model. The present promise uses no specified hidden factors. The obstruction (2) is an alternative output, with no implication of hardness.

This investigation develops the proposal in ChatGPT 6.3 Pro's guidance to retain complete failed products. The sparse action learner, the panel calculation and the alternatives above were developed in this round by OpenAI Codex.
