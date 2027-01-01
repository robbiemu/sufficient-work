# Learning a low-rank correction to a table of characters

A change on one row class need not stay constant across that class after we estimate the column labels. Even a small list of possible label offsets can induce many different changed rows. Instead of trying to place each column at its true label, keep the first usable estimate. The correction to this approximate table can have **small real rank**. We can test successive predictions in that rank.

## A scalar-entry theorem

Let $A$ be a supplied raw sign Hadamard of order $n$. Let $E=\mathbb F_2^m$ have size $N$ with $n\le N\le Pn$, $\chi_t(x)=(-1)^{t\cdot x}$. The labels $t_i\in E$ of rows are distinct. Those of columns, $x_j\in E$, occur with multiplicity at most $P$. Both lists are given. Write $I=\{t_i\}$. Assume
$$
          M_{ij}=\chi_{t_i}(x_j) A_{ij},\qquad
          \operatorname{rank}_{\mathbb R}M\le P,\qquad
          \|M_{:j}\|_{\mathcal A}\le P\quad\text{for each }j.          \tag{1}
$$
Column functions are extended by zero from $I$ to $E$. We use
$\widehat f(q)=N^{-1}\sum_t f(t)\chi_t(q)$ and $\|f\|_{\mathcal A}=\sum_q|\widehat f(q)|$. Take $P\ge2$ an integer bounded by a power of $\log(2n)$ and supplied as an upper bound.

Under (1), deterministic $\widetilde O(n)$ **charged** work, including all raw sign probes, suffices to recover a linear circuit of size $\widetilde O(n)$ for $A$. The [circuit theorem](../kh-sprint-2026-12-19/h1/circuit.md#statement) gives [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and the transforms on all $m_0\ge1$ real inputs in $\widetilde O(m_0n)$ work. This is the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement), including large integer registers with short indices. The only transform used on such registers to find the representation is public Walsh. No fast queries on the supplied table are assumed.

The procedure can also run on proposed labels without the promise, provided their lengths, distinctness and multiplicity are checked first. Check the norm in (1) on every retained column by Walsh transform and stop that run if a check or the rank bound fails. An unverified prediction from such a run need not be correct. This distinction will matter when choosing labels.

## A bounded interpolation

Use a nonsingular $k$-by-$k$ minor of $M$, reading its entire rows and columns. Start with any one cell. Use the $k$ columns $\psi_a$ of this minor extended to all physical rows as basis columns. Solve for each column $j$ its coefficients $\alpha_a(j)$ matching $M_{:j}$ on the $k$ pivot rows. If any coefficient has magnitude greater than two, replace that basis column by $j$ and repeat. The absolute determinant more than doubles by multilinearity. At fixed $k$ there are $O(1+k\log(2k))$ such replacements by the determinant bound $k^{k/2}$ and integrality. After stabilization write
$$
            D_{ij}=\sum_{a=1}^k\psi_a(t_i)\alpha_a(j),
            \qquad B_{ij}=\chi_{t_i}(x_j)D_{ij}.
$$

A discrepancy between $B$ and $A$ gives a new pivot since the Schur complement is nonzero. At most $P$ successful sizes occur, each with polylogarithmically many scans of vectors of length $n$ and small exact linear solves. Coefficients have a common denominator at a given stage, with polynomially many in $\log n$ bits by the determinant formula.

First verify the prediction by itself.

* Sum $(D_{ij}^2-1)^2$ over $j$ separately at every $i$. Expanding uses the second and fourth sums of products of the $\alpha_a$ over columns. These tables of sizes at most $k^4$ and all row evaluations cost $\widetilde O(n)$. A positive result gives a row to read.
* For orthogonality set
  $$
     C_{ab}(q)=\sum_j\alpha_a(j)\alpha_b(j)\chi_q(x_j).
  $$
  Then the dot product of predicted rows $t,t'$ is $\sum_{a,b}\psi_a(t)\psi_b(t') C_{ab}(t+t')$. Its squared sum over $t'$ for every fixed $t$ is obtained for all $t$ together by summing
  $$
       \psi_a(t)\psi_c(t)
       \big[(\psi_b\psi_d)*(C_{ab} C_{cd})\big](t)
  $$
  over $a,b,c,d$, using ordinary XOR convolution. Every $\psi$ is zero off $I$. The diagonal contributes exactly $n^2$. A larger sum gives a row, then a scan finds a nonorthogonal pair, one of which must be wrong. All transforms have length $N$.

We are left with two genuine sign Hadamards $A$ and $B$, with the predicted $B$ fully specified by public data. If there is any difference, we find one in $\widetilde O(n)$ total cost as follows.

## Finding a large discrepancy class in the proof

Put $R=(M-D)/2$, of real rank at most $2P$. For each $j$ let $C_j$ be the set of labels where $R_{:j}\ne0$. The sign test and the zero extensions give
$$
         1_{C_j}=(1_I-M_{:j}D_{:j})/2,\qquad
         \|1_I\|_{\mathcal A}\le P^2,\qquad
         \|1_{C_j}\|_{\mathcal A}\le 2P^3
$$
since $1_I=M_{:j}^2$, products multiply the norm bounds and $\|D_{:j}\|_{\mathcal A}\le 2P^2$. Also $\|R_{:j}\|_{\mathcal A}\le 2P^2$.

Let $S=\bigcup_j C_j$ have size $s>0$. Some $C_{j_*}$ has at least $s/(2P)$ elements, since the columns in any basis of $R$ see every nonzero row. Apply the [dense-piece lemma](indicator.md#obtaining-a-dense-piece-for-analysis) at norm bound $2P^3$, with its parameter $H$. Set
$$
     \Gamma=4P^3 H,\qquad
     Y=t_0+U,\quad u=|U|,\quad Z=C_{j_*}\cap Y,\quad d=|Z|.
$$
Then $s/\Gamma\le d\le u\le s$ and $\|1_Z\|_{\mathcal A}\le 2P^3\le\Gamma$. All large constants are explicit here to keep track of the loss. The bound $\Gamma$ remains polylogarithmic. The algorithm knows none of $S,j_*,Y,Z,d$ and tries all dyadic $u\le n$.

### A vector concentrated on few columns

Identify $t\in I$ with its physical row. Write $x_*=x_{j_*}$. On physical columns form in the proof
$$
      v=\frac1d\sum_{t\in Z} A_{t,j_*}\frac{A_t-B_t}{2},\qquad
      w=\frac1d\sum_{t\in Z} A_{t,j_*}B_t .
$$
Thus $v_{j_*}=1$. The norms of $w$ and $2v+w$ are both $\sqrt{n/d}$. In particular $\|v\|_2\le\sqrt{n/d}$ and $\langle v,w\rangle=-\|v\|_2^2$. Orthogonality against unchanged rows gives
$$
         v=\sum_{t\in S} c_t B_t,\qquad
         1\le\sum |c_t|\le\sqrt{s/n}\|v\|_2\le\sqrt\Gamma,\qquad
         \frac1d\sum_{t\in Z}c_t B_{t,j_*}
                =\|v\|_2^2/n\ge1/s.                                \tag{2}
$$
The last equality uses $B_{t,j_*}=-A_{t,j_*}$ on $Z$. This sign is important. Other columns need not disagree on the same rows.

We will use $\|v\|_1\le N\Gamma^6/u$. To see this choose a basis $r_a$ of columns of $R$ maximizing absolute determinant on a fixed set of independent rows of full rank for $R$. Every column is a combination of the $r_a$ with coefficients of magnitude at most one, by the same replacement formula as before. This choice costs the algorithm nothing. Expanding $v_j$ gives
$$
    d|v_j|\le N\sum_a
            |\widehat{1_Z M_{:j_*}r_a}(x_j+x_*)|.
$$

There are at most $\Gamma$ terms of Walsh norm at most $\Gamma^3$ and each label occurs at most $\Gamma$ times. This proves the claim since $d\ge u/\Gamma$.

### Why a large response can be found on the ambient group

Define on $E$
$$
        h_l(x)=\sum_{t\in S} c_t\psi_l(t)\chi_t(x),\qquad
        g(x)=\frac1d\sum_{t\in Z}\chi_{t+t_0}(x+x_*).
$$
Each $h_l$ has Walsh norm at most $\sqrt\Gamma$. Also $g$ is constant on cosets of $U^\perp$ with $\mathbb E_E |g|\le\Gamma/d$. Expanding (2) gives
$$
    \mathbb E_E g(x)\chi_{t_0}(x+x_*)\sum_{l=1}^k\alpha_l(j_*)h_l(x)
          =\frac1d\sum_{t\in Z} c_t B_{t,j_*}\ge 1/s.
$$
Some coset average of some $\chi_{t_0}h_l$ therefore has magnitude at least $d/(2ks\Gamma)\ge1/(2\Gamma^3)$.

For every prospective $u=2^b$ use the [base points](moving.md#base-points-on-every-possible-coset) in dimension $m$, taking $T:E\to\mathbb F_2^b$ from the rank disperser list and $X_z=z+\operatorname{im}T^\top$ for shifts $z$ from a multiset of bias at most $\Gamma^{-6}$. One $T$ is injective on $U$. For that $T$ the intersections with the good coset are affine images of the shifts, so their test average changes by at most $\sqrt\Gamma\,\Gamma^{-6}$. There is a sampled base point $x$ with
$$
                        |h_l(x)|\ge 1/(3\Gamma^3).                   \tag{3}
$$

## Sampling kernels of the learned prediction

The identities $c_t=\langle B_t,v\rangle/n$ (zero off $S$ for $t\in I$) imply
$$
    h_l(x)=\frac Nn\sum_{a=1}^k\sum_j
        \lambda_{la}(x+x_j)\alpha_a(j)v_j,\qquad
        \lambda_{la}=\widehat{\psi_l\psi_a}.                         \tag{4}
$$
Compute each kernel by public Walsh transform. Its absolute mass is at most $P^2\le\Gamma^2$. Keep only shifts $q$ with
$$
                 |\lambda_{la}(q)|\ge u/(N\Gamma^{15}).
$$
Omitted terms cost at most $2\Gamma^{-7}$ by the $\ell_1$ bound on $v$, $k,N/n\le\Gamma$ and $|\alpha|\le2$. For each $l,a$ the retained set $Q$ has size at most $\Gamma^{17} N/u$.

Use $P$ slots at each label for all its physical columns, placing zeros in the unused slots. For every $X_z,l,a$ with nonempty $Q$, choose a multiset of shifts from $Q$ weighted by $N|\lambda_{la}(q)|$, which are positive integers on $Q$. In the retained part of (4) replace the sum over shifts by this empirical mean times $\sum_{q\in Q}|\lambda_{la}(q)|$, retaining the signs of the kernel. One such sample works simultaneously for all $x\in X_z$ and all slots, for this $l,a$.

Here are the required tolerances. For each $a'$ and slot, let $j$ be the physical column at that slot of $x+q$. Require empirical error at most $\Gamma^{-20}$ under the normalized weights on all functions of $q$
$$
       \operatorname{sgn}(\lambda_{la}(q))
                 \alpha_a(j)\alpha_{a'}(j)\chi_t(q),\qquad
                 x\in X_z,\quad t\in E,
$$
with zero at missing slots. This uses the [simultaneous sampler](moving.md#simultaneous-sampling-at-many-base-points). Indeed round the signed coefficient in $[-4,4]$ within $\Gamma^{-20}/4$ toward zero on a dyadic grid, by binary search. Its signed bits have values in $\{0,1,-1\}$, with place values summing to less than eight. Include all bits, slots and $a'$ as separate constraint lists in a single sampler at accuracy $\Gamma^{-20}/32$. Zero coefficients simply omit the term in a signed list. The two rounding costs and bit errors sum to less than the required tolerance. Evaluating the aggregate comparison separately by list type respects the bound of $N$ base points per type. All types together multiply the work by a polylogarithmic factor. In particular $|X_z||Q|\le N\Gamma^{17}$, which pays for constructing the coefficients.

Expand $v_j$ using (2) and the representation of $B$. Since $\chi_t(x_j)=\chi_t(x)\chi_t(q)$ on a matching slot, the corresponding error in (4) is at most
$$
    (N/n) k^2 P\, \Gamma^2 \sqrt\Gamma\,\Gamma^{-20}
                          \le\Gamma^{-13}.
$$
No unknown coefficient is needed to choose the sample. This is the reason for requiring accuracy simultaneously on the full set of ambient characters.

## Returning to scalar entries

By (3) some resulting empirical expression has magnitude at least $1/(4\Gamma^3)$. Its sum of absolute multipliers on the physical entries $v_j$ is at most
$$
                   (N/n)kP\cdot2\Gamma^2 \le2\Gamma^5 .
$$
Therefore some sampled physical column has $|v_j|\ge\Gamma^{-10}$. The algorithm does not know which one. But the definition of $v$ forces
$$
                |Z\cap C_j|\ge d\Gamma^{-10}\ge u\Gamma^{-11}.
$$
The indicator of this intersection has norm at most $\Gamma^2$. This turns one large value into a row sample guarantee even though the columns of $R$ can have different supports.

Try the rank disperser maps $R_0:E\to\mathbb F_2^b$ independently of $T$. Probe every physical row with $R_0t_i$ in a multiset of bias at most $\Gamma^{-15}$ on $b$ bits, at each of the sampled physical columns for this scale. Keep only full-rank maps. With $R_0$ injective on $U$, the inverse on $Y$ is affine. Sampling via that inverse changes the last density by at most $\Gamma^{-13}$, so the probes hit a discrepancy. Zero-dimensional maps and bias tests use the unique target point. A single scale and map pair uses $\widetilde O(N/u)$ rows and $\widetilde O(u)$ columns. Charge all their pair probes, all maps, all scales, and all pivot steps. The total is $\widetilde O(n)$.

This proves recovery. Once correct, the predicted matrix has a circuit with $k$ branches. In branch $a$ multiply input $j$ by $\alpha_a(j)$, sum at equal $x_j$, take a length-$N$ Walsh transform, extract the outputs at $t_i$ and multiply by $\psi_a(t_i)$. Sum the branches. Circuit constants have polylogarithmic bit lengths. All sampler calculations use the larger register convention of the cited theorem.

## Small rank, many different rows

Take $E$ of dimension $m\ge4$ and let the true table be ordinary Walsh. Give the rows their true labels and assign columns the labels of a permutation made by swapping one disjoint pair in each of the $m$ unit directions. Leave other sites fixed. Such pairs can be chosen greedily. For each new direction there are $2^{m-1}$ disjoint pairs and at most $2(m-1)$ forbidden sites.

Then $M$ has the constant column and the $m$ independent character columns at those unit frequencies, hence rank $m+1$, column Walsh norms one, and **all $2^m$ rows different**. Starting with row zero and any unchanged column, the first prediction $D$ is all ones. Its table $B$ is a genuine Walsh permutation. Testing the prediction's Gram alone would stop too early. For $m=4$ take swaps $(0,1),(4,6),(3,7),(2,10)$. The first nonzero column differences of $M-D$ have support on four distinct hyperplanes, and no row differs on every column.

The general test uses the product of two kinds of compression. Rank localizes a column seeing many wrong rows, and the Walsh norm makes both the localization and the sampling cheap. Low real rank alone does not bound that norm. The result assumes usable labels and (1). Arbitrary sign Hadamards need not come with such labels.
