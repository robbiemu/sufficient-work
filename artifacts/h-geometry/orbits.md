# Two batches using periods of the first replies

Here is another way to get [near-linear recovery in two batches](scores.md) for [one dense cut](dense.md). It allows all the hidden suffixes to have different corrections. The condition is on **how many slots occur in each unresolved group** after using the common rows in the first batch. Even the total multiplicity of a label can be large.

## What the first replies partition

Use the [one-cut notation](scattered.md#one-hidden-space-and-many-copies). Along with the anchor and unit reads we may prescribe any $\mathrm{poly}(n+1)$ common rows in advance. At each label put the multiset of correction patterns on those rows. The function of labels so defined includes empty lists. Compute the period space $P$ of this function in the label space and put $U=P^\perp$ in the row space. This takes near-linear time by sorting the multisets, coding them by integers and annihilating the Walsh support of that code, as in [the dense algorithm](dense.md#second-batch-and-recovery-with-a-given-cut-bound). With no additional common rows this uses the label multiplicities alone.

At the true cut $c$ one has $V^\perp\subseteq P$ and $U\subseteq V$. For each coset $\Omega=\lambda_0+P$ and each pattern $\rho$ appearing there, let $m$ be its multiplicity per label. If $m=1$ a column of this pattern at its label has already been distinguished from the others. For $m\ge2$ form a group of all physical columns having that pattern and a label in $\Omega$. With $C=2^c$ this is a union of
$$
 M=m|P|/C
$$
slots of size $C$. Indeed a fixed suffix gives the same correction and covers its entire coset of $V^\perp$ once. The individual slots are unknown.

**Claim.** Suppose a polynomial bound $M_0$ in $n+1$ on $M$ in every such group is given. Then the table can be recovered as an exact circuit deterministically in two batches using $d\,\mathrm{poly}(n+1)$ probes and work. The cut position can be hidden. This gives [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for arbitrary banks on this promise by the [circuit selector](../kh-sprint-2026-12-19/h1/circuit.md).

## The scattered reads and their weights

For every $0\le c<n$ use $s=c+1$, $N=2^s=2C$, and [the tuple construction](tuples.md#many-lists-to-choose-from) in the same first batch as the common rows. The case $c=n$ has distinct labels. This time take threshold $K=\max(1,C/64)$ and a multiset $B$ of bias at most $\epsilon=1/(128M_0^2)$, with $M_0\ge1$. At every column assigned an initial word $z$, read the lists
$$
 L_{z+e}=(H^\top(z+e+f))_{H,\,f\in B},\qquad e\in B,
$$
where $H$ runs over the rank maps with $s$ outputs. Thus each column has a menu of initial words for which it already supplies all these patterns.

After the first replies, process guesses with $C\le |P|$ for which the computed $M$ in every unresolved group is at most $M_0$. The following analysis is for the true guess. Work separately in each such group. Assign each physical column to any one of its initial words with free capacity, allowing at most $M$ columns per word. Discard the column from this calculation if it cannot be placed. At most $MC/M=C$ words ever fill. If $K$ columns were discarded, all their initial words would lie in this half of the word space, contradicting the $15/16$ coverage guarantee. Hence fewer than $C/64$ columns are discarded, including when $K=1$.

The point of the capacity limit is to keep any one word from dominating a sum. It can be imposed after the labels are known because the menus are already probed. We do not need to know which slot a column belongs to.

## Measuring the useful directions

Row directions $q$ modulo $U$ are exactly the characters on $P$. Give each column $x$ in the group weight $(-1)^{(\lambda_x-\lambda_0)(q)}$. For analysis let $r_i(z)$ be the sum of those weights assigned to $z$ from slot $i$. Let $s_i$ be the mean weight over the original $C$ columns of that slot. If $q\notin V$ this is zero. For $q\in V$ it is the common sign on the slot.

Use normalized norms over words. Write $d_i$ for the number of discarded columns from slot $i$. With $t$ a word define
$$
 b_i(t)=2\mathbb E_{e\in B}r_i(t+e).
$$
Since $|r_i(z)|\le M$ and $\sum_z |r_i(z)|\le C$, we have $\|r_i\|_2^2\le M/2$. Also $|2\mathbb E_z r_i(z)-s_i|\le d_i/C$. The [averaging inequality](tuples.md#many-lists-to-choose-from) now gives
$$
 \sum_i\|b_i-s_i\|_2
 \le\sqrt2\,\epsilon M^{3/2}+\sum_i d_i/C
 <1/16 .                                                     \tag{1}
$$

Write $\sigma_i(t)$ for slot $i$'s correction pattern on $L_t$. Form the score
$$
 A(q)=\mathbb E_t\sum_\sigma
       \left(\sum_{i:\sigma_i(t)=\sigma} b_i(t)\right)^2 .
$$
This uses only observed data. For each assigned column with word $z$, enter its weight at $(t,\sigma)$ for each $t=z+e$, with its observed pattern there. Scale by $2/|B|$ and count each occurrence. At each $t$ there are at most $M|B|$ entries before grouping by pattern. Enumerate ordered pairs within each pattern, accumulating counts at the sum of the two labels in $P$. A single Walsh transform on $P$ with factor $4/(N|B|^2)$ evaluates all scores at once. This is the same pair count as for [frequent corrections](scores.md#comparing-neighboring-columns). All thresholds can be compared by integer arithmetic.

Compare $A$ with the ideal score replacing every $b_i(t)$ by $s_i$. The two square roots differ by less than $1/16$ by the triangle inequality in the norm over $(t,\sigma)$, using (1) one slot at a time. For $q\notin V$ the ideal score vanishes. For $q\in V$ suppose that for some derivative character $\delta$ on $V$ we have
$$
 \sum_{i:\delta_i=\delta}s_i\ne0.                             \tag{2}
$$
Any two slots with different derivatives have balanced product in $c+1$ bits, even when they belong to different cosets of $V^\perp$. As in [the tuple separation test](tuples.md#many-lists-to-choose-from), outside a fraction at most $\binom M2\epsilon^2$ of words all pattern classes refine the derivative classes. At such a word (2) forces a nonzero integer sum on at least one pattern, giving ideal score at least $1-\binom M2\epsilon^2$ after averaging. Keeping $A(q)\ge1/4$ therefore includes every direction satisfying (2) and includes none outside $V$.

## Why enough directions survive

Let $Q$ be the span of $U$ and representatives of the kept characters for **all** unresolved groups for this guess. We have $U\subseteq Q\subseteq V$. The cosets of $V^\perp$ inside a particular $\Omega$ are indexed by $k=\lambda|_V$ with fixed $k|_U$. For each derivative $\delta$ let $a_\delta(k)$ count the slots of this group with that derivative at key $k$. Its Walsh sums on the affine key space are precisely (2), up to the common sign of the origin choice. The character group is $V/U$. By Walsh inversion the counts are invariant under any translation $\Delta$ of the keys vanishing on $Q$.

Suppose two slots at the same key $k$ and same pattern $\rho$ had different derivatives $\delta_i,\delta_j$ agreeing on $Q$. Put $\Delta=\delta_i+\delta_j$. Invariance gives a slot of derivative $\delta_i$ at $k+\Delta$ in the same group. But the dephased column character on $V$ there is
$$
 (k+\Delta)+\delta_i=k+\delta_j.
$$
It is the same as that of slot $j$ at $k$. Distinct slots have distinct suffixes and these give distinct characters on $V$. The keys differ, a contradiction. Two different slots at the same key already have different derivatives on $V$. Thus a basis of $Q$ distinguishes every unresolved pair by the values of its corrections there, since $F_x(0)=1$.

Read these basis rows for every processed guess on all columns in batch two, together with the [dense list request](dense.md#second-batch-and-recovery-with-a-given-cut-bound). False guesses merely add rows. Match using the common rows and all added rows. For each guess the sum of $|P|$ over the disjoint groups is at most $d$. The pair counts cost $\mathrm{poly}(n+1)$ per word and $N\le2|P|$. The transforms, basis computation, menu construction and all probes fit the claimed bound.

## Example and limit

In the [twin construction](twins.md) take only the mandatory initial lines for computing $P$. Then $P=u^\perp$, $U=\langle u\rangle$ and there is one unresolved group with $M=d/C$. For the [lower-bound widths](twins.md#the-price-of-a-repeated-column-label) this exceeds every fixed polynomial in $n$. The [frequent correction test](scores.md#application-to-the-lower-bound-family) still works. At the other extreme, if $P=V^\perp$, then $U=V$ already and its basis suffices. The argument above covers intermediate cases without requiring an explicit description of which labels form a hidden coset.

Run `python3 -B artifacts/h-geometry/orbits.py` for a [width-256 test](orbits.py) with 16 distinct corrections and 32 repeated labels. The period group has size 32 and the unresolved group consists of four slots. Every repeated pair agrees on $U$. The score keeps representatives $0,135$, giving the basis $19,37,70,135$ after adjoining $U$. This distinguishes all 32 pairs. Replacing both copies of $B$ in the measurement by $\{0\}$ lets all 30 outside representatives through.

The script uses a known cut, all 32 initial words per menu and two maps chosen for the fixture. The multiset has 64 copies of each word and one extra zero, giving bias $1/2049$. Its 13,516 first cells and 1,020 fresh cells exclude the supplied unordered lists. The full menus make the union of 48 tuple rows common to every column. Once the lists are given, the first measurements already distinguish the copies. The replay checks the score and assignment. The extra probe count describes the specified schedule.
