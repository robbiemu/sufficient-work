# From counts in Hamming balls to exact identification

Let $F$ be a known finite family of strings indexed by $D$ positions, with at least two distinct members. Write $p(x,y)=|\Delta(x,y)|/D$ for fractional Hamming distance, where $\Delta(x,y)$ is the set of differing positions. Suppose for every $x\in F$ and $0<r\le1$
$$
 \ln |\{y\in F:p(x,y)\le r\}|\le A r. \tag{1}
$$
Then **$O(A)$ deterministic adaptive coordinate probes** suffice to identify an unknown member in the worst case. The number of batches is $O(1+\log(1/\delta))$ for minimum fractional distance $\delta$. All probes count, with unrestricted computation. There is no alphabet-size factor. In particular if one needs $Q$ probes, some ball centered at a member has log count $\Omega(Qr)$ at its fractional radius $r$.

The tree learns the member exactly. This is stronger than choosing a common mask in the [H1 question](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), but the computation can include exhaustive enumeration. The estimate is one-sided. For two known words differing in one place, $A\ge D\ln2$ yet one probe suffices.

## Sampling a growing set

Put $r_t=2^{-t}$ for $0\le t\le T$ with $r_T\ge\delta>r_{T+1}$. Thus $A r_T\ge\ln2$. We maintain diameter at most $r_t$ at the start of stage $t$. Put
$$
 \gamma_j=\frac1{32(j+1)^2},\qquad \eta_j=\frac{\gamma_j}{100}.
$$
At the start of stage $j$, fix the then surviving family $G_j$. A sampler sees positions in a growing set $E_j$ once each, in stages $s\ge j$. Later presentations can depend on earlier replies. The sampler chooses probes without needing any reply in the current batch.

Use all sequences of $1\le m\le D$ pairs $(x_i,y_i)$ from $G_j$ with nondecreasing deadlines $j\le t_i\le T$ satisfying
$$
 p(x_i,y_i)\le r_{t_i},\qquad p(y_i,x_{i+1})\le r_{t_i}\quad (i<m),
 \qquad h=r_j+\sum_i r_{t_i}.
$$
Here the first inequality is imposed through $i=m$. A position presented at stage $s$ is relevant to this sequence if some pair differing there has deadline at least $s$. Let $R$ count relevant presentations so far. At every prefix the sampler can simultaneously ensure

1. the number of its probes is $O(1+A |E_j|/(\eta_j D))$ for the presented positions,
2. for every sequence with **no relevant position queried by this sampler**, $R/D\le\eta_j h$.

To see this, put $\theta=20A/(\eta_jD)$. If $\theta\ge1$, read all presented positions. Otherwise assign weight $\exp(-10Ah)$ to each sequence. For fixed deadlines the count is at most $\exp(A r_j+2A\sum_i r_{t_i})$ by (1), choosing $x_1$ from $G_j$, then each $y_i$ near $x_i$ and the next $x_{i+1}$ near $y_i$. Even dropping the ordering requirement, total initial weight is at most
$$
 e^{-9Ar_j}\sum_{m\ge1}\left(\sum_{t=j}^T e^{-8Ar_t}\right)^m <1/4,
$$
since the inner sum is at most $\sum_{b\ge0}2^{-8\cdot 2^b}<1/4$.

On a relevant position set the sequence weight to zero if queried and multiply it by $1+\theta$ if skipped. Other sequence weights stay unchanged. Include a separate weight $2^q (1+\theta)^{-a}/4$ after $a$ positions and $q$ queries. Querying with probability $\theta$ would preserve the expected separate weight and would multiply each relevant weight in expectation by $(1-\theta)(1+\theta)\le1$. Choose the cheaper alternative deterministically. The sum stays below one. Hence $q\le2+a\theta/\ln2$ and an unhit sequence has $\exp(-10Ah)(1+\theta)^R<1$. Use $\ln(1+\theta)\ge\theta/2$ for the second guarantee. Reusing a known answer can still count as a probe.

## One batch per scale

Start with $E_0$ all positions, $E_j$ empty for $j>0$. Maintain $E_0\supseteq E_1\supseteq\cdots$ and let sets grow only. At stage zero present all positions to sampler zero. At each later stage $t$ freeze the old sets. For each old layer $E_j\setminus E_{j+1}$, $j<t$, repeat the following operation on its **remaining** positions $L$.

* If two candidates $x,y$ present at the start of stage $t$ have
  $|\Delta(x,y)\cap L|>\gamma_j r_tD$, promote this whole intersection into $E_{j+1}$, remove it from $L$ and record the pair with deadline $t-1$ at level $j$.
* Otherwise finish the layer.

New arrivals are never promoted again at this stage. Present the new positions of each level to its sampler, initializing sampler $t$ with the family at stage start. Let $U_t$ be the union of all newly promoted positions, with $U_0$ the whole domain. In the **same batch** sample $U_t$ with an additional list guaranteeing that any surviving pair differs in at most $r_tD/4$ positions of $U_t$. Such a list of $O(1+A |U_t|/D)$ probes exists by a union bound. There are at most $\exp(2Ar_t)$ ordered pairs. A pair with more discrepancies is missed by a uniform draw from $U_t$ with probability at most $\exp(-r_tD/(4|U_t|))$. For a nonempty union take $\lceil12A |U_t|/D\rceil$ independent draws and then find a successful list by enumeration. An empty union needs none.

After all the replies, every position is covered by the new union or one of the residual layers. The diameter is at most
$$
 \left(\tfrac14+\sum_{j<t}\gamma_j\right)r_t<r_t/2 .
$$
This proves the diameter invariant from initial diameter at most one. After stage $T$ it is below $\delta$ and the answer is unique.

## Why the growing sets stay small

At level $j$, take the sequence of all recorded pairs in order. There are at most $D$ by disjointness of the promoted blocks. A pair recorded at stage $t$ has distance at most $r_t$, as does its second member to the first member of the next pair, since all later candidates survived to the start of stage $t$. Thus these pairs satisfy the sampler conditions with deadlines $t-1$.

No relevant position could have been queried by this sampler. A pair with deadline at least $s$ was selected from candidates surviving **after** the stage $s$ probes. Each position promoted to $E_{j+1}$ had been presented at level $j$ by stage $t-1$ and was relevant then. Without freezing the old sets, this last implication could fail. A probe at a later stage may distinguish an old pair and is harmless. For $z=|E_{j+1}|/D$, the second sampler guarantee and the sizes of the disjoint promoted blocks give
$$
 z\le\eta_j\left(r_j+\sum_i r_{t_i}\right)
 \le\eta_j(r_j+2z/\gamma_j),\quad z\le2\eta_j r_j .
$$
Here $t_i$ denotes a deadline, one less than the stage of promotion. The estimate also holds for no promotions.

Level zero costs $O(1+A/\eta_0)$. All other samplers together cost
$$
 O\left(T+A\sum_{j=1}^T r_{j-1}\eta_{j-1}/\eta_j\right)=O(A)
$$
since $\eta_{j-1}/\eta_j\le4$ and $T+1=O(1/\delta)=O(A)$. The extra lists cost $O(A)$ as well since $\sum_t|U_t|\le\sum_j|E_j|=O(D)$. Ties can use fixed orders. Existence of a tree with the given probe and round bounds also permits finding a minimum-cost tree with that many rounds by finite search, avoiding any exact real weight-comparison issue.

## Consequences for H1

* Take $D=d^2$, $g=\ln(3d)$ and $f(p)=p\ln(e/p)$. Under the external inputs detailed in [the catalogue proof](catalogues.md#inputs-to-the-count), the log count in a fractional ball is $O(\min\{D f(p)^2,D f(p)/g\})$. Dividing by $p$ is bounded by $O(D(1+\ln g)/g)$ uniformly. For $p\ge g^{-2}$ use the second term. For smaller $p$ use the first since $p\ln^2(e/p)$ increases up to $1/e$ and $g^{-2}(1+2\ln g)^2=O((1+\ln g)/g)$. This gives **$O(d^2(1+\ln\ln(3d))/\ln(3d))$** deterministic probes in $O(\log d)$ batches for raw identification. The [generic obstruction](count_barrier.md) shows why the two numerical bounds do not suffice to remove the remaining iterated logarithm.
* For [hidden rank-one grids](grids.md) with leaf order at most $B$, the unconditional local bound is $O(B r\log^2(2d))$ at radius $rd$, so $p=r/d$ and **$O(Bd\log^2(2d))$** probes suffice. For [mixed binary trees](hidden-tree.md), the global lower count at powers of two gives the matching order $\Theta(d\log^2(2d))$ for identification. A selector might not need identification.
* If a family agrees outside $Kd$ specified cells, apply (1) to just these positions. A probe lower bound $Q$ implies a ball of radius $rd$ about a member with log count $\Omega(Qr/K)$ for some $0<r\le K$.

In a four-position example, an early pair disagrees on positions 0 and 2 with deadline zero. When position 2 first enters the sampler at stage one, it no longer counts for that pair. The [finite check](tuples_check.py) tests this distinction with rational weights. With initial witness weights $1/64$, the choices with deadlines are $(0,0,0,1)$, while keeping expired disagreements active gives $(0,0,1,0)$. It also checks an alternative tuple estimate on all 65,519 nonsingleton subfamilies of the 16 row-negations of an order-four Hadamard. For minority fractions $p_i$, $u=\max p_i$, $v=\mathrm{mean}\,p_i$ and $k=\lceil1/u\rceil$, the expected fraction of varying cells in $k+1$ independent family draws is at least $0.3v/u$ there. The general proof above does not rely on this finite observation.
