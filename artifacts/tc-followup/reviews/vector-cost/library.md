# A finite library that forces 64 individual rows

Consider the [three-query instance](../../information/three-queries.md)
with the [verified scales](../margin-geometry/review.md) at $(n,k)=(64,16)$.
Even when the request and a library of 65 possible gradient arrays are
announced in advance, **64 individual rows can be necessary**. One exact
weighted squared norm identifies the array. Only the active index is unknown
in this finite experiment. All counts concern oracle replies.

## One changed row per alternative

The first and last strict masks $A,B$ occur together at score arguments
$1/2,64$. They are disjoint. Make a cycle alternating between their two
sorted lists and a second cycle on the other 32 labels in increasing order.
Let $v$ be the successor of $u$. All 64 unordered edges are distinct.

Write $\rho=4/5$, $g=1/65536$ and $s=1/512$. Take the baseline candidate
Gram $G^\circ$ from the unit-diagonal restoration with $T^\circ/\gamma$ having
diagonal one and off-diagonal $\rho-g$. For each label $u$ set
$$
G^u=G^\circ+\gamma s(e_u e_v^\top+e_v e_u^\top).
$$
For any two distinct centered masks $a,b$, the two diagonal entries and
cross entry of the corresponding block of $T^u/\gamma$ are
$$
x=1+2s a_u a_v,\quad y=1+2s b_u b_v,\quad
z=\rho-g+s(a_u b_v+a_v b_u).
$$
Every entry stays within $g+9s/8<1/320$ of the central matrix. Thus
the [cube bound](../../information/margin.md) supplies positive definite
hidden Grams for all cases with identical prescribed blocks. The [exact
check](check.py) tries all 16 local patterns in $\{-1/4,3/4\}^4$ and checks
$z^2\ge(\rho+g)^2xy$ or $z^2\le(\rho-g)^2xy$, with $x,y,z>0$.

For $A,B$ the baseline answer is no. On the alternating cycle,
$x=y=1-3s/8$ and $z=\rho-g+5s/8$. On the outside cycle,
$x=y=1+s/8$ and $z=\rho-g+s/8$. Both give yes with gap at least $g$.

Fix a hidden factor for the baseline. For alternative $u$, every hidden
dot among rows other than $u$ is unchanged. One orthogonal map aligns all
those rows to the baseline, leaving only row $u$ different. Use this fixed
array in the library. On the baseline, any algorithm skipping $u$ sees an
identical transcript on alternative $u$. Exact deterministic answers
require every row. For distinct prime weights $w_i$, the
weighted squared norm increases by $2\gamma s w_u w_v$, unique per edge.

## Exact randomized cost on that request

With a hard cap of $q$ rows and independent coins the minimum worst-case
error on this library is
$$
p_q=\frac{64-q}{128-q},\qquad 0\le q\le64 .
$$
Couple runs by the same coins. Whenever the baseline correctly receives
no, at least $64-q$ alternatives have the same transcript and fail.
Thus any maximum error $p$ satisfies $64p\ge(64-q)(1-p)$. For equality
sample $q$ distinct rows uniformly. Answer yes on detecting a change.
Otherwise answer yes with probability $p_q$. The baseline error is $p_q$
and each alternative has error $(1-q/64)(1-p_q)=p_q$.

At 63 rows this gives $1/65$. A 5% target takes 61 rows on this library.
The lower bound carries to a larger family containing these arrays.
The matching rule uses the known library and a single fixed request.
