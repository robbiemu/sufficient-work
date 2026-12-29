# Recovering the hidden space when most patterns are unique

The [period method](orbits.md) limits how many slots contribute to each group. Dropping crowded cells instead allows both large groups and large multiplicities.

## Condition and claim

Use [one dense cut](scattered.md#one-hidden-space-and-many-copies), $C=2^c$, $R=d/C$. There are $R$ slots, each carrying one correction on a coset of $C$ labels. At $c=n$ there is no ambiguity. For each candidate $c<n$ take $N=2C$ words on $s=c+1$ bits and the [tuple lists](tuples.md#many-lists-to-choose-from)
$$
 L_t=(H^\top(t+f))_{H,\,f\in B}
$$
with all rank maps of output length $s$ and a multiset $B$ of bias at most $1/8$ generated in polynomial time in $n+1$. Write $\sigma_i(t)$ for slot $i$'s correction pattern on $L_t$.

Suppose at the true cut at most $1/64$ of the $RN$ pairs $(i,t)$ have the same pattern as some **other slot at that word**. No slot identities are given. The first replies determine $V$ for the true guess in $d\,\mathrm{poly}(n+1)$ operations. Running all guesses gives the [exact circuit](dense.md) in two deterministic batches with near-linear probes and work, hence [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on this promise by [charged selection](../kh-sprint-2026-12-19/h1/circuit.md).

## Give each observed pattern one place

Take the anchors and unit rows. Use the [word menus](orbits.md#the-scattered-reads-and-their-weights) with $K=\max(1,C/64)$ and the $B$ just specified. At each column take $L_z$ and every $L_{z+e}$ for $e\in B$ for every menu word $z$ in batch one.

In physical order, assign each column to any of its menu words $z$ for which the pair $(z,\text{its pattern at }z)$ has not been used. If there is none, discard it for this calculation. Each slot now has at most one assigned column per word, even though we do not know the slots.

Let $\eta\le1/64$ be the fraction of nonunique pairs. At most $4\eta$ of the slots can have more than a quarter of their words nonunique. For every other slot, a menu choice can be blocked either by that slot on at most $C$ words, or by another slot on at most $N/4$ words. If $K$ columns of this slot were discarded, their menus together would hit at most $3N/4$ words, contradicting coverage of more than $15N/16$. Thus the overall discarded fraction satisfies
$$
 \rho\le4\eta+1/64\le5/64.                                  \tag{1}
$$

## Bound the interference

For a row $q$ give column $x$ weight $(-1)^{\lambda_x(q)}$. Let $r_i(z)$ be the weight of slot $i$'s assigned column at $z$, or zero when absent. Put
$$
 b_i(t)=2\mathbb E_{e\in B}r_i(t+e),\qquad
 D(q)=R^{-1}\sum_i\mathbb E_t b_i(t)^2.
$$
The complete-slot mean is a sign for $q\in V$, zero otherwise, by uniformity on the label coset. The mean of $b_i$ is within $\rho_i$ of this value, where $\rho_i$ is the discarded fraction in slot $i$. Since $\mathbb E_z r_i(z)^2\le1/2$, the [averaging inequality](tuples.md#many-lists-to-choose-from) bounds the variance of $b_i$ by $2/8^2$. Averaging $(1-\rho_i)^2\ge1-2\rho_i$ or $\rho_i^2\le\rho_i$ gives
$$
 D(q)\ge 1-2\rho\quad(q\in V),\qquad
 D(q)\le \rho+2/8^2\quad(q\notin V).
$$

Compute a substitute $A(q)$. At each assigned column with word $z$, enter one occurrence for each $e\in B$ at the cell $(t,\sigma)$ given by $t=z+e$ and its observed pattern on $L_t$. Count repetitions in $B$. Drop cells with more than $|B|$ occurrences. For the rest square the sum of the weights scaled by $2/|B|$, sum these squares and divide by $RN$. As in [the period method](orbits.md#measuring-the-useful-directions), count ordered label differences then use one Walsh transform on all labels. Each retained occurrence participates as first entry in at most $|B|$ pairs. Sorting before dropping cells and the full transform fit the near-linear bound.

A unique slot at $t$ makes at most $|B|$ contributions there. Its contribution to $A$ equals the one in $D$, including zero if absent. For a cell with $l\ge2$ possible slots the computed square is between zero and four, even if the cell is dropped. The intended sum of $l$ squares is between zero and $4l$. Hence
$$
 |A(q)-D(q)|\le4\eta.
$$
By (1) the threshold $A(q)\ge1/2$ picks exactly $V$. Take a basis of the span of the selected addresses per guess so a false guess cannot cause too many reads. Include all these bases in the second batch along with the [ordinary second request](dense.md#second-batch-and-recovery-with-a-given-cut-bound). The true basis identifies every derivative character and distinguishes the slots at any given label.

## Many copies of the same label

Take $n=2c$ large. Choose a prefix map taking the physical units to distinct nonzero $c$-bit words spanning that space. Extend to invertible hidden row coordinates $Y=(p,v)$. With $X=(a,j)$, $X(0)=0$, set $g(0,j)=0$, $g(p,0)=0$ and $g(p(e),j)=v(e)\cdot j$ at the units $e$. Every unit label is the character of $p\cdot a$ and has multiplicity $R$. Likewise one may take $n^2$ further common rows with distinct unused prefix images and set their corrections to one. Choose all remaining $g(p,j)$ for $j\ne0$ independently and fairly.

For this example take $B$ to be the concatenation of translates of a bias-$1/8$ multiset by $2(n^2+n+1+3n)$ distinct offsets, counting multiplicities. This preserves the bias and gives at least that many distinct words. Some rank map has transpose surjecting onto the prefix coordinates by extending the prefix equations by one independent form. Each projected prefix then has two preimages. Thus even after omitting all prescribed values there are at least $3n$ distinct free prefixes on this part of each list. At any word and pair of suffixes, equality of patterns requires agreement on at least $3n$ independent fair comparisons. This includes comparison with suffix zero. A union bound over $2C\binom R2$ choices gives failure probability at most $2C\binom R2\,2^{-3n}$. So there exist instances with every pattern unique. Recovery itself is deterministic.

At the other extreme, if all but two slots have the same correction and $R$ is large, nearly every pair $(i,t)$ is nonunique. There are at most three patterns per word, so $A(q)\le12/R$ on **every** direction. For $R>24$ the threshold rejects them all. A correction occupying more than half of the columns cannot itself witness a nonzero eligible direction in [the frequent correction argument](scores.md) because all its columns have different labels. In between, the [combined argument](combined.md) tolerates polynomially many copies of a pattern at every word for bounded label multiplicity.
