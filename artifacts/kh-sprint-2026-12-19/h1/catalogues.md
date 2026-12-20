# Localizing the row counts for a raw Hadamard table

This is a conditional refinement of the [cofactor probe bound](cofactors.md) for [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). All sign tables have order $d\ge 2$. A probe gives one specified entry. Access during setup counts. The identification algorithms in this note may perform unrestricted computation. In particular the deterministic one can enumerate all candidates before choosing a probe.

**Claim, using the stated preprint inputs below.** For an arbitrary sign center $A$ and $0<r\le d$, the natural logarithm of the number of labelled sign Hadamards differing from $A$ in at most $rd$ positions, with the count floored at one, is
$$
O\left(\min\left\{r^2\log^2(2d/r),\ \frac{rd\log(ed/r)}{\log d}\right\}\right). \tag{1}
$$
Consequently every supplied sign Hadamard can be identified deterministically in
$$
O\left(\frac{d^2(1+\log\log(3d))^2}{\log d}\right) \tag{2}
$$
adaptive probes. A uniform random list of
$$
O\left(\frac{d^2(1+\log\log(3d))}{\log d}\right)
$$
probes suffices for uniqueness for each fixed input with failure probability at most $d^{-10}$. No single list working for every input is asserted. These claims improve the rate obtained from the global count alone in [the earlier argument](extensions.md). They still fall short of near-linear deterministic selection, even counting only entries.

## Inputs to the count

Use [Blackthorn, *An upper bound of exp(O(n²/log n)) on the number of Hadamard matrices*, v1, Proposition 2.3 and the proof of Theorem 3.1, Steps 1–3](https://hexagonmath.org/pdf/2612.00850v1). The following are the precise dependencies. They concern counting integer matrices with given Gram matrix. Here use the sign case with ambient dimension $d$, Gram $dI$ and the paper's row norm parameter equal to one. This note does not independently prove those inputs.

Order the rows of a real Hadamard sign table arbitrarily. Immediately before a row $i$ let $S$ be the rows already specified. At scale $R$ let $D_R(i)$ be the increase in the paper's minimum potential on adjoining $i$ and let $K_R(i)$ be the drop in dimension of the largest minimizing space. Both are nonnegative. The needed facts are as follows.

1. Along the order, $\sum_i K_R(i)\le d$. Each $D_R(i)$ is nondecreasing in $R$. Over any suffix of length $s$,
   $$
   \sum_{\rm suffix}D_2(i)\le s\log 2,\qquad
   \sum_{\rm suffix}\big(D_{2R}(i)-D_R(i)\big)\le s\log 2.
   \tag{3}
   $$
   In fact the common orthogonal complement just before this suffix has dimension $s$ since the specified rows are orthogonal. In the paper's scale telescope (3.3) all competing dimensions at this prefix are at most $s$, so changing $R$ to $2R$ decreases the prefix minimum by at most $s\log 2$. The final minimum is zero. Use $R=1$ for the first inequality, since the minimum at scale one is zero (integer subspace covolumes are at least one, and dimension zero is allowed).
2. Suppose $2\le R\le 2\log^2(3d)$ and at the current row
   $$
   D_R(i)<(\log d)/10,\qquad K_R(i)<\lfloor d^{1/10}\rfloor.
   $$
   Apply the paper's terminal-pair argument to just the prefix **through** $i$, with all preceding rows as anchors. Only one row remains, so the two tests suffice. Its component in the anchor span is fixed. For the component in the minimizing space, the log number of choices is $O(d^{2/5}\log^4(3d))$ by Step 3. For the remaining orthogonal component, Step 3 places it in one translate of an $R$-weakly stable lattice determined by the preceding rows. Only these catalogue properties are used.

**Restrict the last component to the local ball.** If row $i$ differs from its given center row in $t$ cells, its Euclidean distance from that row is $2\sqrt t$. Orthogonal projection does not increase this distance. Divide by $R$ and apply the first bound of Proposition 2.3 to this ball, with radius $2\sqrt t/R$. The resulting count is at most $2\binom{d+b}{b}$ for $b=\lceil16\pi e\, t/R^2\rceil$. With $f(t)=t\log(ed/t)$ and $f(0)=0$, the log count for the **whole** candidate row satisfying the two tests is therefore
$$
O\left(d^{2/5}\log^4(3d)+\frac{1+\log R}{R^2} f(t)\right). \tag{4}
$$
For $t/R^2<1$ the binomial logarithm is $O(\log(3d))$. Otherwise use $\log\binom{d+b}{b}\le b\log(e(1+d/b))$ and $t\le d$. The center need not satisfy any of the projection or Gram constraints.

## Charging the expensive rows

For each candidate order its rows by increasing $t_i$, the number of differences from the corresponding physical row of $A$. Encode the permutation and all $t_i$ in $O(d\log(3d))$ bits. The values $f_i=f(t_i)$ are nonnegative and nondecreasing. Hence any set of indices meeting each suffix of length $s$ in at most $\beta s$ members satisfies
$$
\sum_{i\ {\rm in\ set}} f_i\le\beta\sum_i f_i .
$$
Indeed write the weight sequence as the sum of suffix indicators times successive differences, starting with $f_1$. This use of every suffix charges few expensive rows even if the changes are concentrated.

Use the same dyadic scales $R_j=2^{j+1}$ as the paper, $j=0,\ldots,T$, stopping at the first $R_T\ge\log^2(3d)$. Use thresholds
$$
w_j=\left(\frac1{20}+\frac1{100}\sum_{a=1}^j2^{-a/2}\right)\log d <(\log d)/10.
$$
All tests use the **same** growing prefix in the order just sent. For every row record one of the following cases, including a scale if needed. This costs $O(d\log(3d))$ bits overall. For a short list of possible rows the encoder can send the index in a fixed order, with rounding costing at most one bit. Reconstruction need not be fast.

* If $K_{R_j}(i)\ge\lfloor d^{1/10}\rfloor$ at any scale, send the entire row. Over all scales this costs $O((T+1)d^{19/10})$ bits by the rank bound.
* In all other rows, find the first $j$ with $D_{R_j}(i)\ge w_j$, if one exists. At $j=0$, send just the differing set at cost $O(1+f_i)$. By (3), in every suffix of length $s$ there are $O(s/\log d)$ such rows. At $j\ge1$, the increase over the preceding scale is at least $2^{-j/2}(\log d)/100$. By monotonicity and (3), the count in each suffix is $O(2^{j/2}s/\log d)$. The preceding scale passed both tests, so use (4) at $R_{j-1}=2^j$. The part depending on $f_i$, summed over all these rows and all $j\ge1$, costs at most
  $$
  O\left(\frac{\sum_i f_i}{\log d}\sum_{j\ge1}(1+j)2^{-3j/2}\right).
  $$
* If no threshold is reached, use (4) at the final scale. Its coefficient on $f_i$ is $O(1/\log d)$.

The additive term in (4) occurs at most $d$ times. By concavity $\sum_i f_i\le d f(r)$ since $\sum_i t_i\le rd$. Therefore the total log count is bounded by
$$
O\left(\frac{d f(r)}{\log d} + (1+T)d^{19/10}+d^{7/5}\log^4(3d)\right).
$$
For $r\ge d/\log^2(3d)$ the first term absorbs both remainders for large $d$. For smaller $r$, the [cofactor estimate](cofactors.md) alone implies the second bound of (1), since $(r/d)\log(ed/r)\log d=O(1)$ throughout that interval. This proves (1). Constants can cover bounded widths. At $r=d$ the second bound gives the cited global rate. The localization is useful when only a small fraction of cells disagree.

## A suffix where equality matters

At order four, negate one row of the Walsh center and consider the original Walsh matrix. The sorted costs come from distances $(0,0,0,4)$. Just before the final row, the orthogonal complement is the line spanned by that primitive row of length two. The minimum is $\min(0,\log(2/R))$ and the final minimum is zero. Thus $D_4-D_2=\log 2$ attains (3) with $s=1$. Sorting is essential. With unsorted distances $(4,0,0,0)$ the first position alone has density at most $1/4$ in every suffix yet carries the entire weight.

## Turning local counts into queries

At each nonsingleton node of the [greedy identification tree](cofactors.md#the-adaptive-tree) let $u$ be the largest cell minority probability over the current uniform family. Let $x$ be the log candidate count. At least half the family is in a ball of radius $2ud^2$ about its majority table. The minimum distance gives $ud\ge1/4$. Thus (1) gives
$$
x=O\left(d^2\min\left\{u^2\log^2(e/u),\ \frac{u\log(e/u)}{\log d}\right\}\right).
$$
The additive $\log 2$ is absorbed for $ud\ge1/4$. A query of this cell drops $x$ by at least $u$. Group steps with $2^{-a-1}<u\le 2^{-a}$, $a\ge1$. Starting at the **first** step in this range, all further drops are nonnegative. Hence even if the path returns to the range many times, the total number of its steps there is
$$
O\left(d^2\min\left\{2^{-a}(1+a)^2,\ \frac{1+a}{\log d}\right\}\right).
$$
Sum the second estimate up to $\lceil\log_2\log(3d)\rceil$ and the geometrically decaying first estimate thereafter. This gives (2).

For a fixed input, split all other tables into shells with distance in $(rd/2,rd]$, $r=d/2^a\ge1$. The log shell size divided by $r$ is bounded by
$$
O\left(d\min\left\{2^{-a}(1+a)^2,\ \frac{1+a}{\log d}\right\}\right).
$$
The maximum is $O(d(1+\log\log(3d))/\log d)$, by cutting at $2\lceil\log_2\log(3d)\rceil$ for the geometric tail. With $q$ independent uniform addresses (repetitions allowed) the chance a specified competitor survives is at most $\exp(-qr/(2d))$. Take $q$ at least four times $d$ times the maximum log shell size per $r$, plus $48d\log(3d)$. A union bound over the shells gives the stated failure probability. This is uniqueness among exact Hadamards and says nothing about the cost of finding the completion.
