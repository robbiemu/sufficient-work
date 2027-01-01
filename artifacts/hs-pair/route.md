# One measured rectangle per group can carry the entire answer

This removes the distinguished outer transform from an extension of [grid cancellation](grid.md). Only the **matched rectangles** are constrained. Even on those rectangles we need neither the Walsh tiles of [the earlier diagonal construction](../hs-transcripts/matched.md) nor a single known representative of a repeated class. The coarse grouping is still supplied.

## Statement

Let $A$ be a raw sign Hadamard of dyadic order $d$. Partition its physical columns into sets $X_b$ of sizes $C_b$. Give corresponding pairwise disjoint row sets $Y_b$ of sizes $R_b$. Take these sizes dyadic with $n_b=R_b C_b/d$ a positive integer. Assume that on $Y_b\times X_b$ there are at most $n_b$ distinct columns up to negation and at most $n_b$ distinct rows up to negation. This is a promise, independent of any assumptions on the other rectangles except full orthogonality.

Use the actual column types up to sign on this rectangle, denoting the type of $j\in X_b$ by $h(j)$. Suppose each bank member on this block has form
$$
          x_{ij}=\tau_j c_{i,b,h(j)},\qquad \tau_j\in\{-1,1\}
$$
using **one** sign per physical site across the bank. Write $r_b=C_b/n_b$. Require for all $i,b$
$$
 r_b\|c_{i,b,:}\|_2\sqrt{\ln(4mn_b)}
                  \le \|x_i\|_2\sqrt{\ln(4md)}.                       \tag{1}
$$
No signs, bank coefficients or fine labels need be supplied.

Deterministic exact-real work
$$
                  \widetilde O\left(md+\sum_b n_b^2\right)
$$
suffices, with at most $\widetilde O(d+\sum_b n_b^2)$ scalar matrix probes in addition to $md$ bank reads, for a **final** shared mask meeting [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). A bank member may be zero. All bank tests cost $O(md)$ once the types are available. Take the vector across inputs at one member of a type as its coefficient vector and compare all others up to a common sign. Zero vectors in an all-zero type can use either sign.

## Orthogonality determines what leaves the rectangle

In one rectangle omit the index $b$. If $h$ columns agree up to sign, put their orienting signs on them and zero elsewhere. The complete raw output has squared norm $dh$. The indicated rows alone carry $Rh^2$. Thus $h\le d/R=C/n$. The count of types forces equality everywhere. Each such orienting vector produces **zero** output outside $Y$. The identical argument with the roles reversed gives exactly $n$ row types, each of size $R/n$.

The $n$ orienting vectors have disjoint supports. Their full outputs are orthogonal and supported on $Y$. On $Y$ they are $r$ times representatives of the column types. Removing the duplicate rows and signs therefore gives a raw order-$n$ Hadamard $F$. In particular, on this one rectangle,
$$
                   A[k,j]=\alpha_k\beta_j F[g(k),h(j)] .
$$
Recover the labels, signs and $F$ using [the two-sided algorithm](twosided.md), in $\widetilde O(R+C+n^2)$ work. Either choice of representative signs suffices.

Choose a shared mask $z$ for the $m$ coefficient vectors in this block by the [ordinary scan](../kh-sprint-2026-12-19/h1/scan.md) on $F$. Put $s_j=\beta_j\tau_j z_{h(j)}$ on $X$. Each signed bank vector there is a linear combination of the orienting vectors, so contributes nothing outside $Y$. On $Y$ the response at a physical row is
$$
                 \alpha_k r \left(F\operatorname{diag}(z)c_i\right)_{g(k)}.
$$
The scan and (1) give the desired inequality on each output, since the other blocks contribute zero. The scans cost $\widetilde O(\sum_b(n_b^2+mn_b))$. The two lengths summed across rectangles are at most $2d$, giving the claim. For $\sum_b n_b^2\le md$ up to logarithms this meets the full work budget on the promised inputs.

One can use a specified fit $\widehat x_{ij}=\tau_j c_{i,b,h(j)}$ with common site signs as well. Subtract the fitted bank from the actual input, and add $\|x_i-\widehat x_i\|_1/\sqrt2$ to the left of (1). Every sign row has unit maximum entry, so this suffices even outside the chosen rectangles.

## Example and boundary

Take $d=l^2 n$ with $l\ge n$ and $l$ disjoint squares of side $ln$. For flat inputs of magnitude $1/\sqrt d$ satisfying the sign condition, $l\|c_i\|_2=1$ on every block. The column classes can be arbitrarily permuted within a block. The work is near-linear since $ln^2\le d$. At $n=1$ we recover exact peak one for a single flat input. At $n>1$ a pair that disagrees on **half the positions of every block** is covered whenever the disagreement is a union of whole column types.

For example (4) of [the two-axis comparison](cross.md) works with the outer factors replaced by arbitrary independent sign Hadamards $P_b,Q_{a,y}$ of order $l$,
$$
                A[(a,y,u),(v,j,b)]=P_b[a,v]H_{a,b}[y,j]Q_{a,y}[u,b].
$$
Orthogonality follows by the $v,j,b$ sums in that order. Use the rectangles $a=b$ and permute and sign within each coarse group. Both fine partitions on the matching rectangles are hidden. For $l=n=2$ with all factors raw Walsh, take the relative pattern $(-1)^j$. On block $b$ use $(-1)^{bv}$, giving raw responses on unscaled sign inputs of magnitude four where $y=0,1$ respectively, zero elsewhere. Reversing only one $v$ at a given $(j,b)$ breaks the common bank condition. In general, identical ranks of the rectangles alone cannot guarantee a suitable mask from that part of the table, by the [sixth moment example](../hs-transcripts/saturated.md).

At $n=1$ the square rank-one result also needs the coarse grouping. This construction supplies a reason that arbitrary unknown outer factors can be harmless when enough of that grouping survives. It leaves the discovery cost in general open.
