# Finding distinguishing rows from frequent corrections

Scattered first reads can remove the [fixed-line penalty](twins.md) for the very tables used to force it. The recovery here uses **two deterministic batches and near-linear total time**, including address selection. It allows an arbitrary permutation of the columns, even one changing which column becomes the anchor. A second [rule using the periods of the labels](orbits.md) works under a different hypothesis.

## A sufficient condition

Use [one dense cut](scattered.md#one-hidden-space-and-many-copies) at an unknown position $c$, $C=2^c$, hidden linear row space $V$ of size $d/C$, and the dephased corrections $F_x$ and labels $\lambda_x$. For a correction $F$ write $\delta_F$ for its derivative character on $V$. Assume a supplied polynomial bound $b$ on the largest label multiplicity and a supplied $0<\alpha\le1$ with polynomial reciprocal in $n+1$.

Call a row $v$ eligible if there is a set $A$ of at least $\alpha d$ physical columns with the following properties.

* They all have the same correction $F$ and the same bit $\lambda_x(v)=p$.
* Every column $y$ with $\lambda_y(v)\ne p$ has $\delta_{F_y}\ne\delta_F$.

Neither $A$ nor $F$ nor any eligible row is supplied. Suppose for each two columns with the same label **some eligible row distinguishes their corrections**. Then we can recover the exact [dense circuit](dense.md) in two batches with $d\,\mathrm{poly}(n+1)$ probes and work. In particular this gives the [HS selector](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for arbitrary banks on this class in $\widetilde O(md)$ exact-real time via [charged circuit selection](../kh-sprint-2026-12-19/h1/circuit.md).

## Comparing neighboring columns

Use the [first panel](scattered.md#a-first-panel-that-works-before-the-labels-are-known) with $t$ the least power of two at least $\max(2b,8/\alpha^2)$. Include the anchors and unit rows. Denote the extra rows at column $y$ by $P_y$. Take an [$\epsilon$-biased multiset](../kh-sprint-2026-12-19/h1/polynomial.md#an-upper-tail-bound-for-small-bias-translates) $E$ on physical column indices with $\epsilon\le\alpha^3/8$. For every pivot column $x$ and each $e\in E$, put $y=x+e$ and also probe column $x$ at $P_y$. These are all first-batch addresses. Mark the incidence by
$$
 B(x,e)=[F_x=F_y\text{ on }P_y].
$$
The test can give many false matches. We will use a squared average to prevent other pivots from cancelling a reliable signal.

For each row address $w$ score
$$
 S(w)=\mathbb E_x\left(\mathbb E_{e\in E} B(x,e)(-1)^{\lambda_{x+e}(w)}\right)^2 .
$$
Compute all scores together. At each pivot enumerate ordered pairs of matching incidences and increment the count at the sum of their two labels. The Walsh transform of these counts divided by $d|E|^2$ gives exactly $S$. Repetitions are counted. The entire calculation costs $d\,\mathrm{poly}(n+1)$ elementary operations on short integers. We can use a dyadic lower bound for $\alpha$ and rational thresholds of polynomial bit length.

### Signal

Fix an eligible $v$ and its witness of density $\mu=|A|/d$. For each slot having opposite bit at any of its columns, the entire slot's correction disagrees with $F$ on half the rows by the derivative hypothesis. This disagreement is specified by at most $c+1$ bits. Fewer than $K=\max(1,C/t)$ of its $C$ columns can miss the disagreement on their own lists. Even if the bit is not constant on the slot, this bounds all its opposite-bit false matches to $F$. Taking the union over $d/C$ slots gives a set of bad columns of density at most $1/t$.

For $x\in A$, multiply the inner average at $v$ by $(-1)^p$. This is at least the fraction of its neighbors in $A$ minus the fraction in the bad set. The average of $1_A(x)1_A(x+e)$ is at least $\mu^2-\epsilon\mu$ by expanding $1_A$ in Walsh characters and bounding the nonconstant sum by $\epsilon\operatorname{Var}(1_A)$. Each $x+e$ is uniform for uniform $x$. The total signed correlation restricted to pivots in $A$, normalized over all pivots, is therefore at least
$$
 \mu^2-\epsilon\mu-1/t\ \ge\ \mu^2/2 .
$$
Cauchy on these pivots gives $S(v)\ge\mu^3/4\ge\alpha^3/4$.

### How many rows can score highly?

For a set of $k$ proposed rows form the local Gram matrix $G_x$ of their sign strings $((-1)^{\lambda_{x+e}(w)})_{e\in E}$ with the normalized inner product. Write $G=\mathbb E_x G_x$. For real coefficients $a_w$,
$$
 a^\top G a
 =d^{-1}\sum_\lambda \#\{x:\lambda_x=\lambda\}
             \left(\sum_w a_w(-1)^{\lambda(w)}\right)^2
 \le b\sum_w a_w^2 .
$$
For each entry of $G_x$ we are averaging a sign function of the physical neighbor on $x+E$. The [variance bound](tuples.md#many-lists-to-choose-from) gives $\mathbb E_x\|G_x-G\|_F^2\le k^2\epsilon^2$. The local sum of squared inner products with $B(x,\cdot)$ is at most $\|G_x\|_{\rm op}$ since this vector has norm at most one. Thus
$$
 \sum_{w\text{ proposed}} S(w)\ \le\ b+k\epsilon .
$$
There are at most $8b/\alpha^3$ scores at least $\alpha^3/4$. Read all those rows on every column in batch two, together with the [dense list request](dense.md#second-batch-and-recovery-with-a-given-cut-bound). The recovered corrections at each repeated label now have distinct observed patterns and can be assigned to the physical columns. Both requests depend only on the first replies.

## Application to the lower-bound family

Take the [construction in equation (2)](twins.md#independent-choices-at-a-common-row), including arbitrary offsets satisfying its zero and unit conditions. In its original notation the labels are all of $u^\perp$, each twice. The correction exponent is
$$
 \lambda(v)f_1+\kappa f_{2,\tau}.
$$
At fixed $\kappa=0$ and fixed $\lambda(v)$ the correction is common to $d/4$ columns. The derivative in direction $u$ of the exponent is $\lambda(v)$, independently of $\kappa$ and $\tau$. Therefore opposite bits have different derivative characters. At row $v$ the actual column exponent is $\kappa$, separating every pair. The same holds at $v+u$ since the column exponent has derivative $\lambda(v)$ along $u$.

Permuting columns and changing the anchor to the old column $x_0$ adds the same label $\lambda_{x_0}$ to all labels and multiplies all corrections by the same $F_{x_0}$. Both comparisons of derivative characters and distinctions within a pair survive. Arbitrary signs on the axes cancel in dephasing. Thus $v,v+u$ remain eligible with $\alpha=1/4$, even for a column anchor with old $\kappa=1$. This uses the zero and unit conditions of the original presentation. It does not require the newly dephased table to have a globally uncorrected copy at each label of one parity.

Here even a threshold of $1/64$ works with $t=128$ and $\epsilon\le1/256$. There are two disjoint witnesses of density $1/4$ for either useful row. Each gives a signed correlation of at least $1/16-1/1024-1/128>1/20$. Summing the two separate lower bounds on squares gives $S\ge 2\cdot4/20^2>1/64$. The list length bound follows again from $k/64\le2+k/256$.

In the original anchored order a simpler test works. Whenever both columns at a label visibly disagree with their unit characters, $\lambda(v)=1$, because the $\kappa=0$ copy at bit zero has correction one. Among bit-one labels more than half are detected this way by the panel, losing at most $2(K-1)$ per coset of $V^\perp$. A proper affine subspace of that bit-one half of $u^\perp$ contains at most half its points. Thus these equations recover $v$ up to adding $u$. The score proof permits an arbitrary column anchor with the original row origin.

The conclusion is specific to a frequent correction that carries information about the relevant label direction. The example in [which every possible space is hard to span](directions.md) still has the two frequent corrections. In a general one-cut table each slot can instead have its own distinct correction on only $C$ columns. The frequency hypothesis can then fail even at multiplicity two.

## Replay and a failed shortcut

Run `python3 -B artifacts/h-geometry/scores.py`. At width 256 the [finite test](scores.py) uses two sampled rows at each column (seed 37) and 64 distinct offsets of bias $1/8$. It takes the 256 combinations of eight swaps in [the twin fixture](twins.py) and one signed shuffle for each of 256 possible column anchors, using seed 41 for signs and shuffles. All 131,072 scores agree with direct evaluation. In each case the selected rows are precisely $0,7,56,63$. With scale $1{,}048{,}576$ the smallest numerator at 56 is 23,618 and the largest outside those four rows is 10,611, across a threshold of 16,384. The schedule costs 28,179 first cells plus 637 fresh cells for assignment. It receives the unordered correction lists for free. In fact given the lists, the earlier cells already distinguish the copies in these tests.

**The small substitute can fail.** Start in the original order. Exchange the copies at labels indexed by the 52 set bits of `0x2a4826a3c5d51815d3128c25252718cc` from bit zero. This leaves the anchor fixed. The numerators at 56 and 63 fall to 15,397. Only 0 and 7 survive, distinguishing none of the pairs. This defeats the short list chosen by this score. It does not preclude other ways of using the first readings. The theorem requires both its covering panel and the smaller bias.

## Even a true slot can share a short pattern with the wrong label class

One cannot simply require $v$ to annihilate all differences of labels whose corrections have the same observed pattern at one center. Take any first schedule of [tuple lists](tuples.md) at a cut where both $C$ and $R$ grow exponentially in $n$. There are just $2C$ centers. Each column receives at least one list, so some center is observed on two physical columns other than the anchor. Fix such a pair and put its common list, zero and the row units into $D$.

A uniform $r$-space $V$ contains any fixed nonzero difference with probability $(R-1)/(d-1)\le 1/C$. Since $|D|$ is polynomial in $n$, there is a $V$ with distinct projected prefixes on $D$ for sufficiently large $n$. In [the twin formula](twins.md#independent-choices-at-a-common-row) take independent $u,v\in V$. For $y=w+\alpha u+\beta v+z$ in $D$, set $a(w)=\alpha+\beta$ and $b_\tau(w)=\beta$ for all $\tau$. These prescriptions are consistent and preserve the unit conditions. Place two nonanchor columns with $\kappa=0$ and opposite $\lambda(v)$ bits on the chosen physical pair. Their corrections are identical on that list. The corresponding label difference does not annihilate $v$.

This also works with extra offsets common to classes of suffixes if they vanish on these same projected prefixes and the anchor class. The collision invalidates an exact equation. Bounding the combined effect of the collisions on a weighted score is a different test.
