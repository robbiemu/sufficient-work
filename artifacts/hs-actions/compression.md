# A price of compressing all the way to one direction

The [quadratic scalar estimator](../kh-sprint-2026-12-19/h1/contrast.md#test) already suffices for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). It would also give cheap **exact identification** of arbitrary smaller labelled sign Hadamards of dyadic orders in deterministic scalar probes. This holds even for implementing just the early stages of the first **actual** flat-input direction construction, without requiring a single proposed score to be returned. The obstruction applies to the intermediate block energies. The final mask in this example can be supplied without a probe.

The distinction matters for a proposed implementation by measuring squared projections instead of finding a direction. Keeping all intermediate energies controlled is a stronger output requirement than controlling the final direction. Compare the [all-shifts argument](../hs-cube/access.md#one-common-basis), the [first comparison](../hs-transcripts/estimator.md#which-quadratic-is-reached) and [unknown-action lists](../hs-structure/motion-products.md#amplifying-long-directions-without-their-images).

## A halfway requirement

All depths count every table read and allow unrestricted arithmetic. Take $d=2Bt$ for dyadic $t,B$. Number columns consecutively in $2t$ groups of size $B$, as $(j,b)$. A deterministic routine on **any** supplied raw order-$d$ sign Hadamard $M$ must leave a transcript admitting linear maps $T_j:\mathbb R^B\to\mathbb R^g$ with
$$
       \|T_j e_b\|\ge\eta\quad\text{for every }j,b,\qquad
       \sum_{j<2t}\|T_j M[p,j,:]^\top\|^2\le \Lambda^2 d
                              \quad\text{for every row }p .        \tag{1}
$$
The **same** maps must work for every completion at that transcript. They may depend on the data seen, need not have orthogonal rows, and can vary with the group. Explicitly choosing them suffices. Use positive $\Lambda,\eta$ with $g,\Lambda,1/\eta$ at most polylogarithmic.

**Claim.** If $B=t^3$, near-linear depth for (1) at all large such widths is equivalent to near-linear deterministic identification in probes, for parameters permitting (1) on known tables. In particular this applies with $g$ from the rotation, $\eta=1/2$ and $\Lambda$ a large absolute constant. The argument only uses an intermediate state. No efficient reconstruction in charged time is asserted.

## Proof

For arbitrary independent raw order-$t$ sign Hadamards $A_b$, set
$$
   U[(a,y),(j,b)]=W_B[a,b]A_b[y,j],\qquad
   M=\begin{pmatrix} U&U\\ P&-P\end{pmatrix},
$$
where $P$ is public raw Walsh of order $Bt$ on the indicated column order. By the independent-block identity and the cancellation between halves these are raw sign Hadamards. One physical read costs at most one private sign. The first $t$ groups are in the left half. For the same order run the routine again on the construction with all $A_b$ transposed. Either order of the two runs works. Intersect both transcripts. The surviving choices are still a Cartesian product by block.

In each of the $V$ still variable blocks choose two surviving tables. Put $D_b$ equal to half their difference, with $m_b$ nonzeros and row and column counts $r_{by},c_{bj}$. Then $m_b\ge t$ by the [minimum distance](../kh-sprint-2026-12-19/h1/local.md#exact-identities-and-encoding). For example if the endpoints are $A,A'$ and $D=(A-A')/2$, then $tD=-A'D^\top A$, an entrywise bound by $|\operatorname{supp}D|$.

In the first run fix $y$ and outer row $a=0$, so all outer signs agree. In the first $t$ groups form the orthogonal direct sum over $j$ of the output vectors. A half-difference contributed by block $b$ is
$$
                  z_{by}=\bigoplus_{j<t} D_b[y,j]\,T_j e_b .
$$
Thus $\|z_{by}\|\ge\eta\sqrt{r_{by}}$. Every signed sum over $b$ of these vectors has norm at most $\Lambda\sqrt d$ by taking half the difference of the outputs on two opposite corners of the surviving product. This uses (1) at **both** corners, projecting away the right half.

Project onto a random unit vector of independent signs divided by $\sqrt{tg}$. Each expected absolute projection is at least $\|z_{by}\|/\sqrt{3tg}$ by interpolation between moments one, two and four. Indeed for the unscaled sign projection the second moment is $\|z_{by}\|^2$ and the fourth at most three times its square. For each fixed projection we can choose the signs on the blocks to add the absolute projections. Consequently
$$
        \eta\sum_b\sqrt{r_{by}}\le\Lambda\sqrt{3tgd}.
$$
The other run gives the same inequality with $c_{bj}$ for fixed $j$.

For a support of size $m$, set $u=\sum_y\sqrt{r_y}, v=\sum_j\sqrt{c_j}$. By Hölder on the nonzero entries,
$$
 m^3\le
 \left(\sum r_y^{-1/2}\right)\left(\sum c_j^{-1/2}\right)
                         \left(\sum\sqrt{r_y c_j}\right)\le (uv)^2 .
$$
Hence $u+v\ge2m^{3/4}$. It follows by adding the two estimates over the rows and columns that
$$
                    V\le (\Lambda/\eta)\,t^{3/4}\sqrt{3gd}=o(B).    \tag{2}
$$

Let $D(t)$ be the optimal worst-case deterministic depth of identifying one labelled order-$t$ table. Answer queries in each block separately so as to lower its remaining identification depth by at most one per local query. Such a reply exists by the decision-tree recurrence. A fixed block has remaining depth zero only when its entire table is determined. With depth at most $P(d)$ per run, (2) gives
$$
           2P(d)\ge(B-V)D(t),\qquad D(t)\le4P(d)/B
$$
for large $t$. Thus $P(d)=\widetilde O(d)$ implies $D(t)=\widetilde O(t)$. Conversely, if identification is cheap, identify the physical table at order $d$ and use free computation to obtain any feasible maps.

## Why this is a real state

Take one all-positive input of length $d$. At the first step of [the actual rotation walk](../kh-sprint-2026-12-19/h1/contrast.md#a-finite-list-of-directions-with-preserved-second-moments), before moving any signs, the real physical test rows are
$$
      \pm\gamma M[p,:]/\sqrt d,\qquad
      \gamma=\sqrt d\,\tanh(\lambda/\sqrt d)/C\longrightarrow e^{-4},
$$
with $\lambda=\sqrt{2\ln(4d)}$, $C=\lceil\lambda e^4\rceil$. All coordinate tests are included as well. There are no discarded entries at large widths. Take the first $\log_2(B/g)$ stages using the algorithm's power-of-two $g$. Each group of $B$ consecutive positions is then compressed to $g$ coordinates. The rotation argument keeps each total squared length within $\beta$ of its initial value at this point. Thus every coordinate test gives $\|T_j e_b\|^2\ge1-\beta$, and the physical rows give (1) with $\Lambda=\sqrt2/\gamma$. The normalized input and all public parameters are fixed before the table is read.

In particular, an estimator working only on the [inner proposals](../kh-sprint-2026-12-19/h1/contrast.md#cost-of-these-comparisons) actually called on that prefix, with the stated accuracy for the comparisons, suffices for the reduction. The prefix calls the scalar estimator only polylogarithmically many times. Even the general test can be restricted to **homogeneous linear** forms in the row entries inside the quadratics here. The affine offsets vanish at this state. Public helper terms are known. The single-label scaling and [gap bit](../kh-sprint-2026-12-19/h1/contrast.md#a-single-label-and-the-gap-bit) versions work with their indicated prefactors. For each possible input correctness of the estimator is only invoked on its own run. At a common leaf every surviving table follows those same choices. We never assume estimates on unpromised arguments.

This proves a probe equivalence for the general scalar estimator too. The reverse implication can use exact evaluation once identification is complete. It also shows that arbitrary signed maps meeting only the two rough estimates in (1) can already be too demanding for a proposed shortcut to signing.

## A free mask and an essential grouping

On this family $Bt=t^4$ is a square dyadic order. Let $f$ use the [paired-bit signs](threshold.md#a-walsh-table-for-one-comparison) on its binary coordinates. The mask $(f,-f)$ on the flat word gives outputs $(0,2Pf)$ of raw peak $2\sqrt{Bt}=\sqrt{2d}$, below the HS threshold. It works without knowing **any** private table. For $t=2$, $B=8$, $d=32$ the raw peak is eight for every one of the compatible tuples. At one physical position of the left half, a change in a private value still moves the compressed vector in that group by twice a whole column of $T_j$.

There is no lower bound here against arbitrary masks or directions on this family. For example, pair corresponding coordinates across the halves before compressing, using $g=1$ and the coefficients $(1,-1)$ on each pair. Every column norm is one. Every first-half row vanishes and every second-half row has squared length $4Bt=2d$ after this operation. Those pairs put both copies of a changing private entry in the **same** output group. Our width argument uses their separation. In the claimed hard state each left group has **one position per private block** and the half boundaries have not yet been combined.

An open question is whether adaptive choices of groups can reach a single useful direction with little information even without the conspicuous duplicate halves. A deterministic super-near-linear lower bound for identification would exclude the fixed compression approach. It would not by itself settle HS.
