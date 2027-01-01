# Testing a moving Hadamard prediction by sampling its projections

A changed column can hide a very small class among many large ones. The [one-column example](cosets.md#finding-all-representatives-in-one-changed-column) rules out finding all the representatives from its row set at the sizes considered here. Instead, try a **whole predicted table**. Test the prediction against itself first. If it is Hadamard, learn a sampling rule from its orthogonal projections. The rule finds a new informative cell, even if the discrepancy lies in a much smaller class than those learned already.

## Conclusion

Use $G=\mathbb F_2^m$, $n=2^m$, $\chi_y(x)=(-1)^{y\cdot x}$. Under either of the following promises there is deterministic charged $\widetilde O(n)$ recovery of a linear circuit of size $\widetilde O(n)$ for the supplied raw sign Hadamard. The only access to the unknown table is by scalar entries.

* **Given labels.** Each row is $\chi_y \sigma_y$. Both axes are labelled. On each of at most $p$ disjoint affine flats of rows there is one common sign multiplier $\sigma_y$, arbitrary as a function of the column. On any remaining rows the multiplier is one.
* **Hidden labels and signs on both axes.** Allow arbitrary independent signed permutations of the preceding table. Require that the union of the flats has density at most $1/4-\delta$.

Here $p,1/\delta\ge 1$ are bounded by powers of $\log(2n)$, with upper bounds given. There is **no restriction on the number of different flat sizes**, no small total edit condition and no low-degree separator requirement. The flats are unknown. The [supplied circuit theorem](../kh-sprint-2026-12-19/h1/circuit.md#statement) therefore gives a sharp shared [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and all the transformed outputs in $\widetilde O(m_0 n)$ charged work for any bank of $m_0\ge1$ real inputs. This is the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement) including packed integer arithmetic, with short indices and all encoding and recovery charged. It gives no comparable bit bound.

## Simultaneous sampling at many base points

Use the following deterministic subroutine with all data public. Let $Q\subseteq G$ be nonempty, with positive integer weights $w_q\le n^{O(1)}$, total $W$. For a nonempty list $X$ of at most $n$ points and known signs $d_{xq}$, put
$$
    f_{xy}(q)=d_{xq}\chi_y(q),\qquad
    a_{xy}=W^{-1}\sum_{q\in Q}w_q f_{xy}(q),\quad x\in X,\ y\in G.
$$
Assume $|X||Q|=\widetilde O(n)$. Given $0<\epsilon\le1$ with polylogarithmic reciprocal, one can construct a common multiset of polylogarithmically many $q$ whose averages of **all** $f_{xy}$ are within $\epsilon$ of $a_{xy}$. The cost is $\widetilde O(n)$ even when there are many more than $n$ constraints.

Take $k=\lceil\log_2(2n|X|)\rceil$ and $M=\lceil 4096k/\epsilon^2\rceil$. After $i$ choices put
$$
           s_{xy}=\sum_{l\le i}(f_{xy}(q_l)-a_{xy}).
$$
For the next choice bisect $Q$ successively, keeping a nonempty half with smaller weighted mean of
$$
                       \sum_{x,y}s_{xy}^{2k-1} f_{xy}(q).
$$
Split by cardinality and use a fixed tie rule. At the singleton, the increment $\Delta_{xy}=f_{xy}(q)-a_{xy}$ therefore satisfies $\sum s_{xy}^{2k-1}\Delta_{xy}\le0$.

Write $D$ for the $2k$-norm of $s$ under the uniform probability measure on pairs, $D'$ for its updated value. Taylor's inequality with $|\Delta_{xy}|\le2$, followed by the power-mean and triangle inequalities, gives
$$
                 (D')^{2k}\le D^{2k}+8k^2(D+2)^{2k-2}.
$$
If $D\ge2k$, then $(D+2)^{2k-2}\le8D^{2k-2}$, so $(D')^2\le D^2+64k$ by the binomial theorem. Otherwise $D'\le2k+2$. Finally $\max |s_{xy}|\le 2\sqrt{(2k+2)^2+64kM}<M\epsilon$.

**Charging the comparisons.** At a bisection compare weighted sums divided by the known weights of the halves. Write $b_q$ for $W$ times the number of occurrences of $q$ among the first $i$ choices, minus $iw_q$. After scaling by $W^{2k-1}$ the numerator for a half $H$ is
$$
       \sum_{y\in G}\sum_{x\in X}
       \left(\sum_{q\in Q} b_q d_{xq}\chi_y(q)\right)^{2k-1}
       \left(\sum_{q\in H} w_q d_{xq}\chi_y(q)\right).                \tag{1}
$$
This is exactly the [sum of products](../kh-sprint-2026-12-19/h1/powers.md#interface) with one bank input, Walsh in the table slot, and base points $x$ as the **list** index, summed inside each output. Use the sign of the indicated integer times $d_{xq}$ in each list. An absolute coefficient exceeding one is implemented by adding the corresponding integer multiple of the column code. Equivalently, in the proof of that subroutine generate the codes for the two vectors $(b_q)$ and $(w_q)$, padded with zeros, using the first in the first $2k-1$ factors and the second in the last. The Fourier identity and rounding estimates there use only a common polynomial upper bound on coefficient magnitudes. Each factor still sums at most $n$ terms. The signs and the support of each list are independent of $y$.

There are $O(k|Q||X|)$ nonzeros and $|X|\le n$ lists. The [transpose computation of column codes](../kh-sprint-2026-12-19/h1/circuit.md#the-only-matrix-dependent-codes) uses the public Walsh butterfly. Thus (1), including all packing and digit recovery, costs $\widetilde O(n)$ operations with $\widetilde O(n)$ bits per integer register. The outer sum over $y$ is charged. This is used only polylogarithmically many times. No such register is sent through the unknown table.

## Testing an orthogonal prediction

The following test is useful beyond the initial labelling step. Suppose the supplied and predicted sign Hadamards have rows
$$
       A_i=\chi_{y_i}\sigma_i,\qquad B_i=\chi_{y_i}\tau_{b(i)} .
$$
The coordinate $y_i$ of each row, group $b(i)$, and multipliers $\tau_b$ are known. The $y_i$ are distinct **within** a group and can repeat across groups. Write $I_b=\{y_i:b(i)=b\}$, use Walsh coefficients $\widehat f(q)=n^{-1}\sum_x f(x)\chi_q(x)$ and let $\|f\|_{\mathcal A}=\sum_q|\widehat f(q)|$. Assume polylogarithmically many groups with $\|1_{I_b}\|_{\mathcal A}\le L$ for a known polylogarithmic $L\ge1$.

Let $S$ be the **physical rows** on which $A_i\ne B_i$, $s=|S|$. Suppose that if $S\ne\varnothing$ then one group $b$ contains rows in $S$ whose labels run through a flat $Y=y_0+U$ of size $u\ge s/P$ with a single common actual multiplier $\sigma$ on those rows. $P\ge1$ is a known polylogarithmic bound. Nothing else about $S$ is supplied. Then a deterministic list of $\widetilde O(n)$ scalar probes, constructed in $\widetilde O(n)$ work from $B$ and the bounds alone, finds a discrepancy whenever one exists.

### Why there is a detectable projection

Assume $S$ nonempty. Put $f=(1-\sigma\tau_b)/2$, a nonzero indicator. On $Y$ the half differences $({B_i-A_i})/2$ are $\chi_y\tau_b f$. All differences belong to the span of the $B$ rows in $S$, by orthogonality against every unchanged row. Pick a coset $K$ of $U^\perp$ meeting the support of $f$. The vector
$$
                 v=\chi_{y_0}\tau_b f 1_K
$$
belongs to this same span, since $1_K$ is a linear combination of characters in $U$. Write $v=\sum_{i\in S}c_i B_i$. Orthogonality gives
$$
      1\le\sum |c_i|\le\sqrt{s}\|v\|_2/\sqrt n
         \le \sqrt P,\qquad
      \mathbb E_K f=\frac{u}{n}\|v\|_2^2\ge\frac us\ge 1/P .           \tag{2}
$$
For the first inequality evaluate on a nonzero site. The second conclusion uses that same inequality and $|K|=n/u$.

Let $\Pi_b$ be the orthogonal projection onto the **predicted** rows in group $b$. On $K$ the function $h=\chi_{y_0}\tau_b\Pi_b v$ has mean at least $1/P$, since $\chi_{y_0}\tau_b 1_K$ belongs to the group span and
$$
               \mathbb E_K h=\mathbb E_K f.
$$
On the full cube $h$ has Walsh norm at most $\sqrt P$, since the projection only retains the summands of group $b$ and the modulation makes these characters.

### Base points on every possible coset

Try every $b$ and every $u=2^r$ for $0\le r\le m$. Try two maps $R,T:G\to\mathbb F_2^r$ of full rank, independently from the [rank disperser list](../../drafts/rank-dispersers-and-hadamard-signing-v2.tex). Each list has size and generation cost polynomial in $m+1$. For some choice both restrictions to $U$ are bijective. Use the zero map at $r=0$. Read on the rows of group $b$ with $Ry_i=0$, at most $n/u$ rows. With the good choice this includes a row of $Y$.

For every $t$ in a multiset of bias at most $1/(4P^2)$ in $G$, use the $u$ base points
$$
                     X_t=t+\operatorname{im}T^\top .
$$
The [field construction](cosets.md#a-common-flat-makes-each-bucket-sparse) costs $\mathrm{poly}(m+1,P)$. For a good $T$, $G=U^\perp\oplus\operatorname{im}T^\top$. Exactly one point $x_t$ of $X_t$ belongs to the unknown $K$. As a function of $t$ this point is an affine surjection onto $K$. Each ambient character evaluated there is constant with the correct value, or a signed nonconstant character of $t$. Thus the average of $h(x_t)$ differs from $\mathbb E_K h$ by at most $\sqrt P/(4P^2)$. Some sampled base point $x\in K$ obeys
$$
                     |(\Pi_b v)(x)|\ge3/(4P).                       \tag{3}
$$

### Sample the projection at these points

For $\lambda(q)=\widehat{1_{I_b}}(q)$ the exact kernel formula is
$$
       (\Pi_b v)(x)=\tau_b(x)\sum_{q\in G}
                    \lambda(q)\tau_b(x+q)v(x+q).                    \tag{4}
$$
Keep only $Q=\{q:|\lambda(q)|\ge u/(8Pn)\}$. Compute $\lambda$ by a Walsh transform. Only $n/u$ summands can be nonzero at any $x$ since $v$ vanishes outside $K$, and $|v|\le1$. This truncation costs at most $1/(8P)$ pointwise. Also $|Q|\le 8PL n/u$ by the assumed Walsh norm. Skip empty $Q$.

For each predicted group $a$, apply the simultaneous sampler at $X_t$ with
$$
     w_q=n|\lambda(q)|,\qquad
     d_{xq}=\operatorname{sgn}(\lambda(q))\tau_b(x+q)\tau_a(x+q),
     \qquad \epsilon=1/(8LP^2).
$$
A **single** multiset must work for all groups $a$, so take the union of their constraint lists inside the sampler. Equivalently use base points $(a,x)$ with repetitions, splitting the power-sum evaluation into one sum per $a$. Take $k$ using the full number of constraints. The proof and cost are unchanged, since each separate calculation has $u\le n$ lists with $u|Q|=\widetilde O(n)$.

Replace the sum on $Q$ in (4) by its signed empirical average times $\sum_{q\in Q}|\lambda(q)|$. This uses the same sample for all summands of $v=\sum c_i B_i$. The empirical error at each base point for a single $B_i$ is at most $L\epsilon$, since $B_i(x+q)=\chi_{y_i}(x)\chi_{y_i}(q)\tau_{b(i)}(x+q)$. Therefore the additional pointwise error at $v$ is at most $\sqrt P L\epsilon\le 1/(8P)$ by (2).

Use every $x+q$ for sampled $q$, $x\in X_t$, on every designated row. This takes $\widetilde O((n/u)u)=\widetilde O(n)$ reads and work per parameter choice, and there are only polylogarithmically many choices. The algorithm need never know $v$, $K$ or $Y$. If all cells agreed with $B$, then on the designated row in $Y$ we would have $f(x+q)=0$ at every sampled site, so also $v(x+q)=0$. This contradicts (3) since the combined error in (4) is at most $1/(4P)$. This proves the test.

## From a test to a circuit

With known coordinates start with the given $y_i$ and access to the normalized rows $\chi_{y_i}\sigma_i$. With hidden coordinates first use [the coordinate procedure](hidden-cosets.md#finding-a-coordinate-system) through recovery of every column label and sign. This part uses $p,1/\delta$, with no size-profile hypothesis. Use its tentative $P_i$ as $y_i$, and start each group with one fixed residual word. Thus $y_i$ is injective within each group. In the normalization of that procedure the clean labels run over the complement of at most $p$ disjoint affine flats, and each exceptional flat translates as a whole, retaining one actual multiplier and one residual word. The tentative labels can repeat across groups. With given coordinates start with just one group.

Maintain groups by equality of the observed multiplier bits on a growing list of full columns, in addition to any starting residual word. There are at most $p+1$ groups. A row outside the exceptional flats always has trivial multiplier and belongs to the all-zero bit signature, including the initial residual. Use the following predictions.

* For the zero signature use the trivial multiplier. All rows outside the flats are then predicted correctly. Even in their absence this choice can be used.
* For every other group read one representative row to obtain its multiplier. Use that on the entire group.

A disagreement with the representative splits a group using the full column of that cell. A disagreement with the zero prediction either does the same or removes the zero signature altogether. Each step learns a new distinction among the actual multipliers **and an additional permanent trivial type**, tracked even if absent. Thus at most $p$ such steps occur.

First test if the prediction is Hadamard. Within a group this holds by distinct labels. Between groups $a,b$ test whether the support of the Walsh spectrum of $\tau_a\tau_b$ meets $I_a+I_b$. Compute all multiplicities of sums by XOR convolution. If there is a hit, recover a pair by scanning one label set. Their predicted rows are nonorthogonal, so at least one of two full reads must expose a disagreement. All these operations cost $\widetilde O(n)$.

If the prediction is Hadamard, apply the test proved above. Indeed the label indicator of a group is a sum of at most $p$ flat indicators and possibly the indicator of the clean complement. Each flat indicator has Walsh norm one. The sum within a group counts each label once, so $L=2p+1$ suffices. The physical discrepancies are a union of entire exceptional flats, each translated to an affine flat of labels within a single group. For $s>0$ a largest such flat has at least $s/p$ points. Use $P=p$. No discrepancy found means the prediction is exact.

Finally perform one modulated Walsh transform per group and use its designated outputs, restoring signs and the physical column order. Repeated labels across groups cause no problem. The resulting circuit has size $O((p+1)n(m+1))$ and can be generated in the charged bound. At order one use a single read.

## Boundary

At the first prediction with no visible change, the one-group projection is the identity. At later predictions the kernel in (4) can have signs and cancellations. Using a fresh sample for each basis row separately would give no single empirical expression that vanishes when all sampled cells agree. The common sampler is what lets the unknown combination in (2) be used.

The proof depends on three quantitative facts. A large flat of discrepancies makes the localized vector possible. A small Walsh norm for each predicted group makes the truncated kernel short. A fast **public** transpose permits the simultaneous comparisons. None is supplied by orthogonality of an arbitrary unknown sign table alone. In particular this does not establish unrestricted HS.
